"""
Tests PRT with flows from a GWF model using CSUB, either
read from files or passed through a GWF-PRT exchange.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from test_prt_quad_hanging_verts import get_gridprops

simname = "prtcsub"
cases = [f"{simname}cg", f"{simname}ib"]
flow_models = ["sto", "csub"]
nreleasepts = 20
sscg = 0.02  # coarse-grained specific storage
ssib = 0.06  # interbed specific storage
fib = 0.4  # interbed fraction of cell thickness
theta = 0.2
beta = 0.05
gammaw = 1.0


def build_gwf_sim(name, ws, mf6, flow_model):
    gridprops = get_gridprops([1.5])
    ncpl = gridprops["ncpl"]
    interbeds = name.endswith("ib")

    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(
        sim, filename="gwf.ims", outer_dvclose=1e-10, inner_dvclose=1e-10
    )
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdisv(gwf, **gridprops)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    chd = [[(0, 0), 3.0]] + [[(0, i), 2.0] for i in range(2, ncpl)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    ss = 0.0
    if flow_model == "sto":
        ss = theta * beta * gammaw
        ss += (1.0 - fib) * sscg + fib * ssib if interbeds else sscg
    flopy.mf6.ModflowGwfsto(gwf, ss=ss, iconvert=0, transient={0: True})
    if flow_model == "csub":
        packagedata = [
            [i, (0, i), "nodelay", 0.0, fib, 1.0, ssib, ssib, theta, 1.0, 1.0]
            for i in range(ncpl)
        ]
        flopy.mf6.ModflowGwfcsub(
            gwf,
            save_flows=True,
            head_based=True,
            cell_fraction=True,
            beta=beta,
            gammaw=gammaw,
            ninterbeds=ncpl if interbeds else 0,
            cg_ske_cr=sscg,
            cg_theta=theta,
            packagedata=packagedata if interbeds else None,
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    if flow_model == "csub":
        add_prt(sim)
        flopy.mf6.ModflowGwfprt(
            sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt"
        )
    return sim


def add_prt(sim):
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowGwfdisv(prt, **get_gridprops([1.5]))
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    dy = 3.0 / nreleasepts
    rpts = [[i, 0, 1, 1.001, (i + 0.5) * dy, 0.5] for i in range(nreleasepts)]
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=nreleasepts,
        packagedata=rpts,
        perioddata={0: ["FIRST"]},
        stop_at_weak_sink=True,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    return prt


def build_prt_sim(name, gwf_ws, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    prt = add_prt(sim)
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / "gwf.hds"),
            ("GWFBUDGET", gwf_ws / "gwf.bud"),
        ],
    )
    return sim


def build_models(test):
    sims = []
    for m in flow_models:
        gwf_ws = test.workspace / f"gwf_{m}"
        prt_ws = test.workspace / f"prt_{m}"
        mf6 = test.targets["mf6"]
        sims.append(build_gwf_sim(test.name, gwf_ws, mf6, m))
        sims.append(build_prt_sim(test.name, gwf_ws, prt_ws, mf6))
    return sims


def get_storage(ws):
    """Total storage flow in each cell"""
    bud = flopy.utils.CellBudgetFile(ws / "gwf.bud")
    total = np.zeros(4)
    for text in bud.get_unique_record_names(decode=True):
        text = text.strip()
        if not text.startswith(("STO-", "CSUB-")):
            continue
        data = bud.get_data(text=text)[0]
        if data.dtype.names:
            np.add.at(total, data["node"] - 1, data["q"])
        else:
            total += data.ravel()
    return total


def check_output(test):
    # the flow models have the same storage flows, into storage
    storage = [get_storage(test.workspace / f"gwf_{m}") for m in flow_models]
    assert storage[0][1] < -0.1
    assert np.allclose(*storage)

    # flows from files for both flow models, and through the exchange for CSUB
    sto, csub, exg = (
        pd.read_csv(test.workspace / d / "prt.trk.csv")
        for d in ("prt_sto", "prt_csub", "gwf_csub")
    )
    # particles cross to the east cells
    for pls in (sto, csub, exg):
        assert pls[pls.ireason == 3].icell.isin([3, 4]).all()
    for pls in (csub, exg):
        cols = ["irpt", "icell", "istatus", "ireason"]
        assert sto[cols].equals(pls[cols])
        cols = ["t", "x", "y", "z"]
        assert np.allclose(sto[cols], pls[cols])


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
