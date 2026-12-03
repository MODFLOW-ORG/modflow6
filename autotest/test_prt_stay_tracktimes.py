"""
Tests user tracking times for particles held in place by the STAY dry
tracking method, released partway through a time step.

Uses the dry cell model from test_prt_dry.py, whose first stress period
is one time step, [0, 1]. Particles are released at 0.5, with tracking
times before, at and after the release.

In `release`, particles stay through the whole time step. In `stop`, a
stop travel time ends tracking before the end of the time step.
"""

import numpy as np
import pandas as pd
import pytest
import test_prt_dry as dry
from framework import TestFramework
from prt_test_utils import get_model_name, get_track_dtype

cases = ["release", "stop"]
RELEASE, TIMESTEP, TERMINATE, USERTIME = 0, 2, 3, 5
TRELEASE = 0.5
TSTOP = 0.75
TRACKTIMES = [0.25, 0.5, 0.75, 0.9]  # 0.9 is after TSTOP


def build_models(test, case):
    name = dry.simname + "_stay"
    gwf_sim = dry.build_gwf_sim(
        name, test.workspace / "gwf", test.targets["mf6"], newton=True
    )
    prt_sim = dry.build_prt_sim(
        name,
        gwf_sim.get_model(),
        test.workspace / "prt",
        test.targets["mf6"],
        dry_tracking_method="stay",
    )
    prt = prt_sim.get_model()
    prp = prt.get_package("prp")
    prp.releasetimes.set_data([(TRELEASE,)])
    if case == "stop":
        prp.stoptraveltime = TSTOP - TRELEASE
    oc = prt.get_package("oc")
    oc.ntracktimes.set_data(len(TRACKTIMES))
    oc.tracktimes.set_data([(t,) for t in TRACKTIMES])
    return gwf_sim, prt_sim


def check_output(test, case):
    prt_ws = test.workspace / "prt"
    prtname = get_model_name(dry.simname + "_stay", "prt")
    trk = pd.DataFrame(
        np.fromfile(
            prt_ws / f"{prtname}.trk",
            dtype=get_track_dtype(prt_ws / f"{prtname}.trk.hdr"),
        )
    )
    assert trk.irpt.nunique() == len(dry.offsets)
    for irpt, recs in trk.groupby("irpt"):
        recs = recs.reset_index(drop=True)
        assert recs.ireason[0] == RELEASE
        assert recs.t[0] == TRELEASE
        assert (np.diff(recs.t) >= 0).all(), f"particle {irpt}: time decreases"

        # period 1, from the release
        p1 = recs[recs.kper == 1]
        if case == "stop":
            times = [0.5, TSTOP]
            ends = [(TIMESTEP, TSTOP), (TERMINATE, TSTOP)]
        else:
            times = [0.5, 0.75, 0.9]
            ends = [(TIMESTEP, 1.0)]
        expected = [(RELEASE, TRELEASE)] + [(USERTIME, t) for t in times] + ends
        assert list(zip(p1.ireason, p1.t)) == expected, f"particle {irpt}"
        if case == "stop":
            assert len(recs) == len(expected)

        ut = recs[recs.ireason == USERTIME]
        assert ut.t.is_unique


@pytest.mark.parametrize("case", cases)
def test_stay_release(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"staytt-{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(t, case),
        check=lambda t: check_output(t, case),
        targets=targets,
        compare=None,
    )
    test.run()
