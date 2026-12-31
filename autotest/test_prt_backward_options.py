"""
Test release, tracking and stopping options when tracking backward.

Times are the flow model's simulation time, and decrease along a track.
Flow is uniform along one row, at a different rate in each stress period.
Some times are chosen so that T - (T - t) is not exactly t, and output
gives them back as they were in the input.
"""

import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name
from test_prt_backward_time_steps import (
    build_gwf_sim,
    build_prt_sim,
    ncol,
    velocities,
    x0,
)

simname = "bko"

periods = [(100.0, 4, 1.5), (50.0, 1, 1.0), (60.0, 3, 1.3), (40.0, 2, 0.8)]
total = sum(perlen for perlen, *_ in periods)
REASON_RELEASE, REASON_USERTIME = 0, 5
TERM_STOPZONE, TERM_TIMEOUT = 6, 10

# the stop zone is a column whose right edge is at x = 50
zone_column = 4
tracktimes = [0.1, 12.3, 150.0, 210.0, total]


def as_rows(times):
    return {"nreleasetimes": len(times), "releasetimes": [(t,) for t in times]}


# name: (release options, release times, end times, end status)
cases = {
    "stop": ({"stoptime": 175.0}, [total], [175.0], TERM_TIMEOUT),
    "travel": (
        {"stoptraveltime": 75.0, **as_rows([220.0, total])},
        [220.0, total],
        [145.0, 175.0],
        TERM_TIMEOUT,
    ),
    # 12 in each of the last two periods, then 11 at a velocity of 0.4
    "zone": ({"istopzone": 1}, [total], [122.5], TERM_STOPZONE),
    "times": (
        as_rows([95.7, 210.0, total]),
        [95.7, 210.0, total],
        [0.0] * 3,
        TERM_TIMEOUT,
    ),
    "rt_dec": (
        as_rows([total, 210.0, 95.7]),
        [95.7, 210.0, total],
        [0.0] * 3,
        TERM_TIMEOUT,
    ),
    # from the end of the simulation, where tracking starts
    "freq": (
        {"release_time_frequency": 60.0, "nreleasetimes": None, "releasetimes": None},
        [10.0, 70.0, 130.0, 190.0, total],
        [0.0] * 5,
        TERM_TIMEOUT,
    ),
    "track": ({}, [total], [0.0], TERM_TIMEOUT),
    "tt_dec": ({}, [total], [0.0], TERM_TIMEOUT),
    # times outside the flow simulation are skipped
    "skip": (as_rows([-5.0, 95.7, total + 10.0]), [95.7], [0.0], TERM_TIMEOUT),
    # deprecated TRACK_DROPPED still accepted with warning
    "drop_dep": ({}, [total], [0.0], TERM_TIMEOUT),
    # ordering errors
    "rt_bad": (as_rows([95.7, total, 210.0]), [], [], None),
    "tt_bad": ({}, [], [], None),
    "rt_fwd": (as_rows([total, 210.0, 95.7]), [], [], None),
    "tt_fwd": ({}, [], [], None),
}

expected_errors = {
    "rt_bad": "RELEASETIMES block entries must strictly increase or strictly decrease",
    "tt_bad": "TRACKTIMES must strictly increase or strictly decrease",
    "rt_fwd": "RELEASETIMES block entries must strictly increase",
    "tt_fwd": "TRACKTIMES must strictly increase",
}

skipped = {
    "skip": [
        "Skipping negative release time (t=-5.0",
        "Skipping release time falling after the end of the simulation "
        f"(t={total + 10.0}",
    ],
    "drop_dep": [
        "TRACK_DROPPED is deprecated in MODFLOW 6.9.0",
    ],
}


def get_distance(t):
    """Get the distance a particle released at the end travels back to time t."""
    times = np.cumsum([0.0, *[perlen for perlen, *_ in periods[::-1]]])
    rates = velocities[::-1]
    distances = np.cumsum([0.0, *(np.diff(times) * rates)])
    return np.interp(total - np.asarray(t), times, distances)


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    sim = build_prt_sim(test.name, gwf_ws, test.workspace / "prt", mf6, periods)
    prt = sim.get_model()
    prp = prt.get_package("prp")
    for name, value in cases[case][0].items():
        setattr(prp, name, value)
    if case.endswith("_fwd"):
        sim.tdis.backward = False
    if case == "zone":
        izone = np.zeros((1, 1, ncol), dtype=int)
        izone[0, 0, zone_column] = 1
        prt.get_package("mip").izone = izone
    if case in ("track", "tt_dec", "tt_bad", "tt_fwd"):
        oc = prt.get_package("oc")
        oc.track_usertime = True
        if case == "track":
            times = tracktimes
        elif case in ("tt_dec", "tt_fwd"):
            times = list(reversed(tracktimes))
        else:
            times = [0.1, 210.0, 150.0]
        oc.ntracktimes = len(times)
        oc.tracktimes = [(t,) for t in times]
    if case == "drop_dep":
        oc = prt.get_package("oc")
        oc.track_release = True
        oc.track_terminate = True
        oc.track_dropped = True
    return build_gwf_sim(test.name, gwf_ws, mf6, periods, True), sim


def check_output(case, test):
    _, trelease, tend, status = cases[case]
    name = get_model_name(test.name, "prt")
    lst = " ".join((test.workspace / "prt" / "mfsim.lst").read_text().split())
    if case in expected_errors:
        assert expected_errors[case] in lst
        return
    for warning in skipped.get(case, []):
        assert warning in lst
    pls = pd.read_csv(test.workspace / "prt" / f"{name}.trk.csv")
    if case in ("track", "tt_dec"):
        assert sorted(pls.t) == tracktimes
        assert (pls.ireason == REASON_USERTIME).all()
    else:
        released = pls[pls.ireason == REASON_RELEASE]
        assert sorted(released.t) == trelease
        ends = pls.groupby("trelease").last()
        assert np.allclose(ends.t, tend)
        assert (ends.istatus == status).all()
    expected = x0 - get_distance(pls.t) + get_distance(pls.trelease)
    assert np.allclose(pls.x, expected, atol=1e-4)


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
        xfail=[False, case in expected_errors],
    )
    test.run()
