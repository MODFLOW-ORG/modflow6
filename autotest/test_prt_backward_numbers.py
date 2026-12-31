"""
Test period and step numbers in backward tracking.

Stress periods and time steps have the flow model's numbers in all input
and output, though they run in reverse. Period block settings apply
until the next block, in the flow model's order. Times are the flow
model's simulation time. Flow is uniform along one row, at a
different rate in each stress period.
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
    "all": {0: [("ALL",)]},
    "first": {0: [("FIRST",)]},
    "last": {0: [("LAST",)]},
    "freq": {0: [("FREQUENCY", 2)]},
    "steps": {0: [("STEPS", 1, 3)]},
    "two": {0: [("FIRST",), ("STEPS", 3)], 2: [("LAST",)]},
    "each": {0: [("LAST",)], 1: [("ALL",)], 2: [("FIRST",)], 3: [("STEPS", 1)]},
    "late": {1: [("ALL",)], 3: [("FIRST",)]},
    "above": {2: [("ALL",)], 4: [("FIRST",)]},
    "open": {1: [("ALL",)], 3: [("FIRST",)]},
}


def get_steps():
    """
    Get the start and end of each time step, by the flow model's period
    and step numbers, in the order of tracking.
    """
    steps, t = {}, 0.0
    for kper, (perlen, nstp, mult) in enumerate(periods, 1):
        weights = mult ** np.arange(nstp)
        for kstp, delt in enumerate(perlen * weights / weights.sum(), 1):
            steps[kper, kstp] = (t, t + delt)
            t += delt
    return {k: steps[k] for k in reversed(steps)}


def is_selected(kstp, nstp, keyword, *values):
    match keyword:
        case "ALL":
            return True
        case "FIRST":
            return kstp == 1
        case "LAST":
            return kstp == nstp
        case "FREQUENCY":
            return kstp % values[0] == 0
        case "STEPS":
            return kstp in values


def get_selected(settings):
    """Get the numbers of the selected time steps, in the order of tracking."""
    selected = []
    for kper, kstp in get_steps():
        blocks = [i for i in settings if i < kper]
        block = settings[max(blocks)] if blocks else []
        nstp = periods[kper - 1][1]
        if any(is_selected(kstp, nstp, *setting) for setting in block):
            selected.append((kper, kstp))
    return selected


def build_prt_sim(name, gwf_ws, prt_ws, mf6, settings):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(sim, backward=True, nper=len(periods), perioddata=periods)
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(
        sim, modelname=prt_name, save_flows=True, print_flows=True
    )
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
            kper: [("BUDGET", *setting) for setting in block]
            for kper, block in settings.items()
        },
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    gwf_sim = build_gwf_sim(test.name, gwf_ws, mf6, periods, True)
    prt_sim = build_prt_sim(test.name, gwf_ws, prt_ws, mf6, cases[case])
    if case == "open":
        prt = prt_sim.get_model()
        prt.prp.packagedata.store_as_external_file("rpts.txt")
        prt.prp.perioddata.store_as_external_file("prp.txt")
        prt.oc.saverecord.store_as_external_file("oc.txt")
    return gwf_sim, prt_sim


def check_output(case, test):
    prt_ws = test.workspace / "prt"
    prt_name = get_model_name(test.name, "prt")
    steps = get_steps()
    selected = get_selected(cases[case])
    assert selected

    # list file
    lst = (prt_ws / "mfsim.lst").read_text()
    pattern = r"Solving:\s+Stress period:\s+(\d+)\s+Time step:\s+(\d+)"
    assert [(int(p), int(s)) for p, s in re.findall(pattern, lst)] == list(steps)

    # flows and budgets are printed for the last step
    # tracked in each period, the flow model's first
    lst = (prt_ws / f"{prt_name}.lst").read_text()
    printed = [(kper, 1) for kper in range(len(periods), 0, -1)]
    pattern = r"INTERCELL FLOW FOR PERIOD\s+(\d+)\s+STEP\s+(\d+)"
    assert [(int(p), int(s)) for p, s in re.findall(pattern, lst)] == printed
    pattern = r"BUDGET .* TIME STEP\s+(\d+), STRESS PERIOD\s+(\d+)"
    assert [(int(p), int(s)) for s, p in re.findall(pattern, lst)] == printed
    pattern = r"FLOW RATES\s+PERIOD\s+(\d+)\s+STEP\s+(\d+)"
    assert [(int(p), int(s)) for p, s in re.findall(pattern, lst)] == printed

    # each track record falls in its time step
    pls = pd.read_csv(prt_ws / f"{prt_name}.trk.csv")
    for p in pls.itertuples():
        start, end = steps[p.kper, p.kstp]
        assert start - 1e-6 <= p.t <= end + 1e-6, p

    # particles are released where tracking enters the selected steps
    releases = pls[pls.ireason == REASON_RELEASE]
    assert list(zip(releases.kper, releases.kstp)) == selected
    assert np.allclose(releases.t, [steps[k][1] for k in selected])

    # the budget is saved for the selected steps, with the times
    # at which the flow model saved its budget for those steps
    bud = flopy.utils.CellBudgetFile(prt_ws / f"{prt_name}.bud", precision="double")
    saved = [(int(p) + 1, int(s) + 1) for s, p in bud.get_kstpkper()]
    assert saved == selected
    assert np.allclose(bud.get_times(), [steps[k][1] for k in selected])
    gwf_name = get_model_name(test.name, "gwf")
    gwf_bud = flopy.utils.CellBudgetFile(
        test.workspace / "gwf" / f"{gwf_name}.bud", precision="double"
    )
    for record in ("totim", "pertim"):
        expected = {
            (int(h["kper"]), int(h["kstp"])): h[record]
            for h in gwf_bud.recordarray
            if h["text"].strip() == b"FLOW-JA-FACE"
        }
        actual = [
            h[record] for h in bud.recordarray if h["text"].strip() == b"FLOW-JA-FACE"
        ]
        assert np.allclose(actual, [expected[k] for k in selected])


# name: whether release times are off by a rounding error
coincident_cases = {"exact": False, "inexact": True}


def get_boundary_times(inexact):
    """
    Get the end of each time step, in the order of tracking, optionally
    earlier by a rounding error, on the side of the step tracked second.
    """
    ends = np.array([end for _, end in get_steps().values()])
    return ends - 2 * np.spacing(ends[0]) if inexact else ends


def build_coincident(case, test):
    """Release at each time step and at release times on step boundaries."""
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    gwf_sim = build_gwf_sim(test.name, gwf_ws, mf6, periods, True)
    prt_sim = build_prt_sim(
        test.name, gwf_ws, test.workspace / "prt", mf6, {0: [("ALL",)]}
    )
    # write release times to full precision
    prt_sim.simulation_data.float_precision = 17
    prt_sim.simulation_data.float_characters = 25
    times = get_boundary_times(coincident_cases[case])
    prp = prt_sim.get_model().prp
    prp.nreleasetimes = len(times)
    prp.releasetimes = [(t,) for t in sorted(times)]
    return gwf_sim, prt_sim


def check_coincident(case, test):
    """
    One particle is released on each time step boundary, under the time
    step tracked first of the two that share it, whether or not the
    release time is off by a rounding error.
    """
    prt_name = get_model_name(test.name, "prt")
    pls = pd.read_csv(test.workspace / "prt" / f"{prt_name}.trk.csv")
    releases = pls[pls.ireason == REASON_RELEASE]
    # tracking starts at the end of the last step, then
    # each step tracked ends where the next one starts
    steps = list(get_steps())
    expected = [steps[0], *steps[:-1]]
    assert list(zip(releases.kper, releases.kstp)) == expected
    assert np.allclose(releases.t, get_boundary_times(False))


@pytest.mark.parametrize("case", coincident_cases)
def test_coincident(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}c_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_coincident(case, t),
        check=lambda t: check_coincident(case, t),
        targets=targets,
        compare=None,
    )
    test.run()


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
