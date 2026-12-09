"""Tracking time equal to the release time, reported right after release."""

import flopy
import pandas as pd
import pytest
from framework import TestFramework

RELEASE, EXIT, TIMESTEP, TERMINATE, WEAKSINK, USERTIME, DROPPED = 0, 1, 2, 3, 4, 5, 6

# records expected at the release time, as (ireason, layer)
expected = {
    # dry cells above the water table
    "dry": [(RELEASE, 1), (USERTIME, 1), (EXIT, 1), (EXIT, 2), (DROPPED, 3)],
    # in the dry part of a partially saturated cell
    "drop": [(RELEASE, 3), (USERTIME, 3), (DROPPED, 3)],
    "weaksink": [(RELEASE, 3), (USERTIME, 3), (WEAKSINK, 3)],
    "stopzone": [(RELEASE, 3), (USERTIME, 3), (TERMINATE, 3)],
    # start of the second time step
    "step": [(RELEASE, 3), (USERTIME, 3)],
}
zrelease = {"dry": 29.0, "drop": 9.5}


def build_models(test, case):
    sim = flopy.mf6.MFSimulation(
        sim_name="reltt", sim_ws=test.workspace, exe_name=test.targets["mf6"]
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(2.0, 2, 1.0)])
    dis = {
        "nlay": 3,
        "nrow": 1,
        "ncol": 5,
        "delr": 10.0,
        "delc": 10.0,
        "top": 30.0,
        "botm": [20.0, 10.0, 0.0],
    }

    gwf = flopy.mf6.ModflowGwf(
        sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON"
    )
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    flopy.mf6.ModflowGwfnpf(
        gwf, save_saturation=True, save_specific_discharge=True, icelltype=1
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[((2, 0, 0), 8.0), ((2, 0, 4), 7.0)]
    )
    if case == "weaksink":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((2, 0, 1), -0.5)])
    ims = flopy.mf6.ModflowIms(
        sim, linear_acceleration="BICGSTAB", outer_dvclose=1e-9, inner_dvclose=1e-10
    )
    sim.register_ims_package(ims, ["gwf"])

    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowGwfdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1, izone=1)
    second = case == "step"
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[
            (0, (0 if case == "dry" else 2, 0, 1), 15.0, 5.0, zrelease.get(case, 5.0))
        ],
        perioddata={0: [("STEPS", 2 if second else 1)]},
        istopzone=1 if case == "stopzone" else 0,
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        trackcsv_filerecord="prt.trk.csv",
        ntracktimes=1,
        tracktimes=[(float(second),)],
    )
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    return sim


def check_output(test, case):
    trk = pd.read_csv(test.workspace / "prt.trk.csv")
    assert (trk.ireason == USERTIME).sum() == 1
    recs = trk[trk.t == trk.trelease]
    assert list(zip(recs.ireason, recs.ilay)) == expected[case]

    # same record as the release, but for the reason
    cols = ["kper", "kstp", "icell", "t", "x", "y", "z"]
    assert (recs[cols].iloc[0] == recs[cols].iloc[1]).all()


@pytest.mark.parametrize("case", expected)
def test_release_tracktime(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"reltt-{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(t, case),
        check=lambda t: check_output(t, case),
        targets=targets,
        compare=None,
    )
    test.run()
