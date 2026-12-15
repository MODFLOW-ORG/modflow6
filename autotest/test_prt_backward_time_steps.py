"""
Test the time discretization check for backward tracking.

One row with uniform flow from left to right, at a different rate in
each stress period. A backward run must use the flow model's periods
and time steps in reverse, with the reciprocal of each multiplier, and
no more periods than the flow model has. Anything else is an error,
unless the flow model has a single time step and no storage: then the
flow is the same at all times, and any time discretization will do.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "bkt"

ncol, delr = 11, 10.0
length = delr * (ncol - 1)
porosity = 0.1
velocities = [0.1, 0.4]
x0 = 85.0

# flow model periods
one = [(100.0, 1, 1.0)]
two = [(100.0, 4, 1.5), (50.0, 4, 1.5)]
two_single = [(100.0, 1, 1.0), (50.0, 1, 1.0)]
reverse = [(50.0, 4, 1 / 1.5), (100.0, 4, 1 / 1.5)]

length_error = "does not match the time discretization of the flow model"
extra_error = "has more stress periods than the GWF BUDGET file"

# name: (flow model periods, storage, PRT periods, expected error)
cases = {
    "rev": (two, True, reverse, None),
    "same": (two, True, two, length_error),
    "samens": (two, False, two, length_error),
    "mult": (two, True, [(50.0, 4, 1.5), (100.0, 4, 1.5)], length_error),
    "extra": (two, True, [*reverse, (100.0, 1, 1.0)], extra_error),
    "split": (two_single, True, [(50.0, 3, 1.2), (100.0, 2, 1.0)], None),
    "onelen": (one, True, [(200.0, 1, 1.0)], length_error),
    "steady": (one, False, [(200.0, 2, 1.5), (300.0, 1, 1.0)], None),
}


def build_gwf_sim(name, ws, mf6, periods, storage):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=periods)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowGwfic(gwf)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    if storage:
        # small enough for the flow to be uniform within each time step
        flopy.mf6.ModflowGwfsto(gwf, ss=1e-12, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            i: [
                [(0, 0, 0), velocities[i] * porosity * length],
                [(0, 0, ncol - 1), 0.0],
            ]
            for i in range(len(periods))
        },
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6, periods):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=periods)
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        backward=True,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[[0, (0, 0, int(x0 // delr)), x0, 0.5, 0.5]],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    gwf_periods, storage, prt_periods, _ = cases[case]
    return (
        build_gwf_sim(test.name, gwf_ws, mf6, gwf_periods, storage),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6, prt_periods),
    )


def check_output(case, test):
    prt_ws = test.workspace / "prt"
    gwf_periods, _, prt_periods, error = cases[case]
    if error:
        lst = " ".join((prt_ws / "mfsim.lst").read_text().split())
        assert error in lst
        return

    pls = pd.read_csv(prt_ws / f"{get_model_name(test.name, 'prt')}.trk.csv")
    end = pls.iloc[-1]
    # "steady" has one flow rate at all times
    periods = prt_periods[::-1]
    v = velocities if len(gwf_periods) > 1 else [velocities[0]] * len(periods)
    distance = sum(vi * perlen for vi, (perlen, *_) in zip(v, periods))
    assert end.istatus == 10, end
    assert np.isclose(end.t, sum(perlen for perlen, *_ in periods))
    assert np.isclose(end.x, x0 - distance, atol=1e-4), end


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
        xfail=[False, cases[case][3] is not None],
    )
    test.run()
