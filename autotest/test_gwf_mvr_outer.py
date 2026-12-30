"""
Water moved from a drain should match the drain's discharge at the heads of
the same time step, in linear models whose heads converge in two outer
iterations, with stresses that change over time. The mover is in a GWF model
or in an exchange between two GWF models, with or without the interface model,
and flow is steady or transient.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "mvrouter-one-ss",
    "mvrouter-one-tr",
    "mvrouter-exg-ss",
    "mvrouter-exg-tr",
    "mvrouter-ifm-ss",
]
nlay, nrow, ncol = 1, 1, 7
top, botm = 0.0, -1.0
cond = 20.0
well_rates = [1.0, 5.0, 2.0]
nper = len(well_rates)
NSTP = {"ss": 1, "tr": 5}


def parse(name):
    _, mover, flow = name.split("-")
    return mover, flow


def add_gwf(sim, name, transient):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=0.05)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0)
    if transient:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.5, transient={0: True})
    return gwf


def build_models(idx, test):
    mover, flow = parse(test.name)
    exchange = mover != "one"
    transient = flow == "tr"
    sim = flopy.mf6.MFSimulation(
        sim_name=test.name, sim_ws=test.workspace, exe_name=test.targets["mf6"]
    )
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, NSTP[flow], 1.0)] * nper)
    flopy.mf6.ModflowIms(
        sim,
        linear_acceleration="BICGSTAB",
        outer_dvclose=1e-6,
        inner_dvclose=1e-9,
    )

    # model with the drain
    gwf1 = add_gwf(sim, "gwf1", transient)
    flopy.mf6.ModflowGwfwel(
        gwf1,
        stress_period_data={i: [[(0, 0, 0), q]] for i, q in enumerate(well_rates)},
    )
    flopy.mf6.ModflowGwfdrn(
        gwf1,
        stress_period_data=[[(0, 0, ncol - 1), top, cond]],
        mover=True,
        pname="drn-1",
    )
    flopy.mf6.ModflowGwfoc(
        gwf1,
        head_filerecord="gwf1.hds",
        saverecord=[("HEAD", "ALL")],
        printrecord=[("BUDGET", "ALL")],
    )

    # model with the stream, which doesn't leak
    gwf2 = gwf1
    if exchange:
        gwf2 = add_gwf(sim, "gwf2", transient)
        flopy.mf6.ModflowGwfchd(gwf2, stress_period_data=[[(0, 0, ncol - 1), 0.05]])
        flopy.mf6.ModflowGwfoc(gwf2)
    sfr = flopy.mf6.ModflowGwfsfr(
        gwf2,
        mover=True,
        nreaches=1,
        packagedata=[(0, (0, 0, 0), 1.0, 1.0, 1.0, 0.0, 0.1, 0.0, 1.0, 0, 1.0, 0)],
        connectiondata=[(0,)],
        perioddata=[(0, "INFLOW", 0.0)],
        pname="sfr-1",
    )
    sfr.obs.initialize(
        filename="sfr.obs",
        continuous={("sfr.obs.bin", "binary"): [("moved", "from-mvr", (0,))]},
    )

    if exchange:
        gwfgwf = flopy.mf6.ModflowGwfgwf(
            sim,
            exgtype="GWF6-GWF6",
            exgmnamea="gwf1",
            exgmnameb="gwf2",
            nexg=1,
            exchangedata=[((0, 0, 0), (0, 0, 0), 1, 0.5, 0.5, 1e-10)],
            dev_interfacemodel_on=mover == "ifm",
        )
        flopy.mf6.ModflowGwfmvr(
            gwfgwf,
            modelnames=True,
            maxmvr=1,
            maxpackages=2,
            packages=[("gwf1", "drn-1"), ("gwf2", "sfr-1")],
            perioddata=[("gwf1", "drn-1", 0, "gwf2", "sfr-1", 0, "FACTOR", 1.0)],
        )
    else:
        flopy.mf6.ModflowGwfmvr(
            gwf1,
            maxmvr=1,
            maxpackages=2,
            packages=[("drn-1",), ("sfr-1",)],
            perioddata=[("drn-1", 0, "sfr-1", 0, "FACTOR", 1.0)],
        )
    return sim, None


def check_output(idx, test):
    _, flow = parse(test.name)
    head = flopy.utils.HeadFile(test.workspace / "gwf1.hds").get_alldata()
    discharge = cond * (head[:, 0, 0, -1] - top)
    obs = flopy.utils.Mf6Obs(test.workspace / "sfr.obs.bin", isBinary=True)
    moved = obs.get_data()["MOVED"]
    assert len(moved) == nper * NSTP[flow]
    # the discharge should vary, or a lag would not show
    assert np.ptp(discharge) > 1.0
    assert np.allclose(moved, discharge, atol=1e-4), f"{moved} {discharge}"

    budget = flopy.utils.Mf6ListBudget(test.workspace / "gwf1.lst")
    discrepancy = budget.get_incremental()["PERCENT_DISCREPANCY"]
    assert np.allclose(discrepancy, 0.0, atol=0.01), discrepancy


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
    )
    test.run()
