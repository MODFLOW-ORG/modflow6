"""
Tests particle tracking in the same simulation as a transient
GWF model with storage. PRT should get the same storage flows
through the exchange as it does from the GWF budget file, so
particles should follow the same paths. Particles cross a
quad-refined cell, where the paths depend on storage flow.

Heads rise, so cells take water into storage. In one case all
cells are confined, in the other all are unconfined.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from test_prt_quad_hanging_verts import get_gridprops

simname = "prtexgsto"
cases = {
    f"{simname}ss": {"strt": 1.0, "west": 3.0, "east": 2.0, "ss": 0.02, "sy": 0.0},
    f"{simname}sy": {"strt": 0.6, "west": 0.9, "east": 0.6, "ss": 0.0, "sy": 0.05},
}
nreleasepts = 20


def add_prt(sim, fmi_ws=None):
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowGwfdisv(prt, **get_gridprops([1.5]))
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    dy = 3.0 / nreleasepts
    rpts = [[i, 0, 1, 1.001, (i + 0.5) * dy, 0.3] for i in range(nreleasepts)]
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=nreleasepts,
        packagedata=rpts,
        perioddata={0: ["FIRST"]},
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    if fmi_ws is None:
        flopy.mf6.ModflowGwfprt(
            sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt"
        )
    else:
        flopy.mf6.ModflowPrtfmi(
            prt,
            packagedata=[
                ("GWFHEAD", fmi_ws / "gwf.hds"),
                ("GWFBUDGET", fmi_ws / "gwf.bud"),
            ],
        )
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])


def build_models(test):
    name = test.name
    case = cases[name]
    mf6 = test.targets["mf6"]
    gridprops = get_gridprops([1.5])
    ncpl = gridprops["ncpl"]

    # flow and tracking in one simulation
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(
        sim, filename="gwf.ims", outer_dvclose=1e-10, inner_dvclose=1e-10
    )
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdisv(gwf, **gridprops)
    flopy.mf6.ModflowGwfic(gwf, strt=case["strt"])
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=1, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=1, ss=case["ss"], sy=case["sy"], transient={0: True}
    )
    chd = [[(0, 0), case["west"]]] + [[(0, i), case["east"]] for i in range(2, ncpl)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    add_prt(sim)

    # tracking with flows read from files
    fmi_sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=mf6, sim_ws=test.workspace / "fmi"
    )
    flopy.mf6.ModflowTdis(fmi_sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    add_prt(fmi_sim, fmi_ws=test.workspace)
    return sim, fmi_sim


def check_output(test):
    # the quad-refined cell takes water into storage
    bud = flopy.utils.CellBudgetFile(test.workspace / "gwf.bud")
    text = "STO-SS" if test.name.endswith("ss") else "STO-SY"
    assert bud.get_data(text=text)[0].ravel()[1] < -0.01

    exg = pd.read_csv(test.workspace / "prt.trk.csv")
    fmi = pd.read_csv(test.workspace / "fmi" / "prt.trk.csv")
    # particles cross to the east cells
    assert exg[exg.ireason == 3].icell.isin([3, 4]).all()
    cols = ["irpt", "icell", "istatus", "ireason"]
    assert exg[cols].equals(fmi[cols])
    cols = ["t", "x", "y", "z"]
    assert np.allclose(exg[cols], fmi[cols], rtol=0, atol=1e-8)


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=build_models,
        check=check_output,
        targets=targets,
        compare=None,
    )
    test.run()
