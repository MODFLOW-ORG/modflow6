"""
Test the time discretization check for backward tracking.

One row with uniform flow from left to right, at a different rate in
each stress period. A backward run must use the flow model's periods
and time steps, in the same order. Anything else is an error, unless the
flow model has a single time step and no storage flow: then the flow is
the same at all times, and any time discretization will do.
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
velocities = [0.1, 0.4, 0.2, 0.3]
x0 = 85.0

# flow model periods
one = [(100.0, 1, 1.0)]
two = [(100.0, 4, 1.5), (50.0, 4, 1.5)]
two_single = [(100.0, 1, 1.0), (50.0, 1, 1.0)]
reverse = two[::-1]

length_error = "does not match the time discretization of the flow model"
number_error = "must have the same number of stress periods as the flow model"

# name: (flow model periods, storage mode, PRT periods, expected error)
cases = {
    "same": (two, "transient", two, None),
    "rev": (two, "transient", reverse, length_error),
    "revns": (two, None, reverse, length_error),
    "mult": (two, "transient", [(100.0, 4, 1 / 1.5), (50.0, 4, 1 / 1.5)], length_error),
    "extra": (two, "transient", [(100.0, 1, 1.0), *two], number_error),
    "fewer": (two, "transient", two[1:], number_error),
    "split": (two_single, "transient", [(100.0, 2, 1.0), (50.0, 3, 1.2)], None),
    "onelen": (one, "transient", [(200.0, 1, 1.0)], length_error),
    "onecsub": (one, "csub", [(200.0, 1, 1.0)], length_error),
    "steady": (one, None, [(300.0, 1, 1.0), (200.0, 2, 1.5)], None),
    "stycsub": (one, "steady csub", [(300.0, 1, 1.0), (200.0, 2, 1.5)], None),
    "stysto": (one, "steady", [(300.0, 1, 1.0), (200.0, 2, 1.5)], None),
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
        # with CSUB, storage is in the CSUB budget terms
        csub = storage in ("csub", "steady csub")
        ss = 0.0 if csub else 1e-12
        if storage in ("steady", "steady csub"):
            flopy.mf6.ModflowGwfsto(gwf, ss=ss, steady_state={0: True})
        else:
            flopy.mf6.ModflowGwfsto(gwf, ss=ss, transient={0: True})
        if csub:
            flopy.mf6.ModflowGwfcsub(
                gwf,
                save_flows=True,
                head_based=True,
                ninterbeds=0,
                beta=0.0,
                cg_ske_cr=1e-3,
                cg_theta=0.2,
            )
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
    flopy.mf6.ModflowTdis(sim, backward=True, nper=len(periods), perioddata=periods)
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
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
        nreleasetimes=1,
        releasetimes=[(sum(perlen for perlen, *_ in periods),)],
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
        assert lst.count(error) == 1
        assert "EXTEND_TRACKING" in lst
        return

    pls = pd.read_csv(prt_ws / f"{get_model_name(test.name, 'prt')}.trk.csv")
    end = pls.iloc[-1]
    # "steady" has one flow rate at all times
    v = velocities if len(gwf_periods) > 1 else [velocities[0]] * len(prt_periods)
    distance = sum(vi * perlen for vi, (perlen, *_) in zip(v, prt_periods))
    assert end.istatus == 10, end
    assert np.isclose(end.t, 0.0)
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
