"""
The checks run on every PRT model's track output should pass for
correct output, and fail if it is altered to break any one of them.
"""

import pandas as pd
import pytest
from framework import TestFramework
from prt_invariants import check_prt_invariants
from prt_test_utils import FlopyReadmeCase, get_model_name

simname = "prtinvar"


def last(tracks):
    """Index of the first particle's termination record"""
    return tracks.index[tracks.ireason == 3][0]


def drop_termination(tracks):
    return tracks.drop(last(tracks))


def repeat_termination(tracks):
    i = last(tracks)
    return pd.concat([tracks[: i + 1], tracks[i:]])


def end_while_active(tracks):
    tracks.loc[last(tracks), "istatus"] = 1
    return tracks


def drop_release(tracks):
    return tracks.drop(0)


def release_late(tracks):
    tracks.loc[0, "t"] += 1e-3
    return tracks


def reverse_time(tracks):
    tracks.loc[2, "t"] = tracks.t[1] - 1e-3
    return tracks


def reverse_step(tracks):
    tracks.loc[1, "kstp"] += 1
    return tracks


def repeat_usertime(tracks):
    i = tracks.index[tracks.ireason == 5][0]
    return pd.concat([tracks[: i + 1], tracks[i:]])


def leave_cell(tracks):
    tracks.loc[1, "x"] += 1.0
    return tracks


def leave_layer(tracks):
    tracks.loc[1, "z"] = 1.001
    return tracks


def skip_cell(tracks):
    return tracks.drop(2)


cases = {
    drop_termination: "not terminated",
    repeat_termination: "not a particle's last",
    end_while_active: "Status does not agree",
    drop_release: "not released",
    release_late: "not at the release time",
    reverse_time: "backwards",
    reverse_step: "backwards",
    repeat_usertime: "reported again",
    leave_cell: "outside its cell",
    leave_layer: "above or below",
    skip_cell: "from a point outside",
}


@pytest.fixture
def sim(function_tmpdir, targets):
    """A simulation which has run, with track files from OC and PRP"""

    def build(test):
        sim = FlopyReadmeCase.get_prt_sim(
            test.name,
            test.workspace,
            test.targets["mf6"],
            nstp=1,
            releasetimes=[0.0],
            trackcsv_filerecord=[f"{simname}_prp.trk.csv"],
        )
        prt = sim.get_model(get_model_name(test.name, "prt"))
        prt.oc.ntracktimes = 1
        prt.oc.tracktimes = [(0.01,)]
        return sim

    test = TestFramework(
        name=simname,
        workspace=function_tmpdir,
        build=build,
        targets=targets,
        compare=None,
    )
    test.run()
    return test.sims[0]


@pytest.mark.parametrize("alter", cases, ids=lambda f: f.__name__)
def test_altered(alter, sim, function_tmpdir):
    paths = list(function_tmpdir.glob("*.trk.csv"))
    assert len(paths) == 2
    tracks = alter(pd.read_csv(paths[0]))
    for path in paths:
        tracks.to_csv(path, index=False)
    with pytest.raises(AssertionError, match=cases[alter]):
        check_prt_invariants(sim)


def test_files_differ(sim, function_tmpdir):
    path = function_tmpdir / f"{simname}_prp.trk.csv"
    tracks = pd.read_csv(path)
    tracks.loc[1, "x"] += 1e-9
    tracks.to_csv(path, index=False)
    with pytest.raises(AssertionError, match="Track file"):
        check_prt_invariants(sim)
