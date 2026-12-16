"""
Test period and step numbers in backward tracking.

Stress periods and time steps have the flow model's numbers in all input
and output, though they run in reverse. Times count back from the end of
the flow simulation. Flow is uniform along one row, at a different rate
in each stress period.
"""

import re

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name
from test_prt_backward_time_steps import (
    build_gwf_sim,
    delr,
    ncol,
    porosity,
    x0,
)

simname = "bkn"

periods = [(100.0, 4, 1.5), (50.0, 1, 1.0), (60.0, 3, 1.3), (40.0, 2, 0.8)]
REASON_RELEASE = 0

# name: period block settings for releases and for saving the budget
cases = {
    "all": {0: ["ALL"]},
}


def get_steps():
    """
    Get the start and end of each time step in tracking time, by the
    flow model's period and step numbers, in the order of tracking.
    """
    steps, t = {}, 0.0
    for kper, (perlen, nstp, mult) in enumerate(periods, 1):
        weights = mult ** np.arange(nstp)
        for kstp, delt in enumerate(perlen * weights / weights.sum(), 1):
            steps[kper, kstp] = (t, t + delt)
            t += delt
    return {k: (t - steps[k][1], t - steps[k][0]) for k in reversed(steps)}


def build_prt_sim(name, gwf_ws, prt_ws, mf6, settings):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(sim, backward=True, nper=len(periods), perioddata=periods)
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name, save_flows=True)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[[0, (0, 0, int(x0 // delr)), x0, 0.5, 0.5]],
        perioddata=settings,
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        budget_filerecord=f"{prt_name}.bud",
        trackcsv_filerecord=[f"{prt_name}.trk.csv"],
        saverecord={
            kper: [("BUDGET", *setting.split()) for setting in block]
            for kper, block in settings.items()
        },
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    return (
        build_gwf_sim(test.name, gwf_ws, mf6, periods, True),
        build_prt_sim(test.name, gwf_ws, test.workspace / "prt", mf6, cases[case]),
    )


def check_output(case, test):
    prt_ws = test.workspace / "prt"
    prt_name = get_model_name(test.name, "prt")
    steps = get_steps()
    selected = list(steps)

    # list file
    lst = (prt_ws / "mfsim.lst").read_text()
    pattern = r"Solving:\s+Stress period:\s+(\d+)\s+Time step:\s+(\d+)"
    assert [(int(p), int(s)) for p, s in re.findall(pattern, lst)] == list(steps)

    # each track record falls in its time step
    pls = pd.read_csv(prt_ws / f"{prt_name}.trk.csv")
    for p in pls.itertuples():
        start, end = steps[p.kper, p.kstp]
        assert start - 1e-6 <= p.t <= end + 1e-6, p

    # particles are released where tracking enters the selected steps
    releases = pls[pls.ireason == REASON_RELEASE]
    assert list(zip(releases.kper, releases.kstp)) == selected
    assert np.allclose(releases.t, [steps[k][0] for k in selected])

    # the budget is saved where tracking leaves the selected steps
    bud = flopy.utils.CellBudgetFile(prt_ws / f"{prt_name}.bud", precision="double")
    saved = [(int(p) + 1, int(s) + 1) for s, p in bud.get_kstpkper()]
    assert saved == selected
    assert np.allclose(bud.get_times(), [steps[k][1] for k in selected])


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
    )
    test.run()
