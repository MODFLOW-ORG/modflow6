"""
Test a constant-head cell on a CHF-GWF exchange.

A one-reach CHF model is connected to a one-cell GWF model by an
exchange with fixed conductance. The exchange is the only
connection of each cell, so in steady state the exchange flow
balances the stress in the other model.

In the chfchd case, the reach has a CHD and the GWF cell a well
pumping water out. In the gwfchd case, the reach receives inflow
and the GWF cell has a CHD.

The CHD rate equals the exchange flow into or out of its cell.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["chfchd", "gwfchd"]
q = 1.0
cond = 1.0
h = 1.0


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(
        sim,
        linear_acceleration="BICGSTAB",
        outer_dvclose=1e-10,
        inner_dvclose=1e-10,
    )

    chf = flopy.mf6.ModflowChf(sim, modelname="chf", save_flows=True)
    flopy.mf6.ModflowChfdisv1D(
        chf,
        nodes=1,
        nvert=2,
        width=1.0,
        bottom=0.0,
        vertices=[[0, 0.0, 0.0], [1, 1.0, 0.0]],
        cell1d=[[0, 0.5, 2, 0, 1]],
    )
    flopy.mf6.ModflowChfdfw(chf, manningsn=0.035)
    flopy.mf6.ModflowChfic(chf, strt=h)
    if name == "chfchd":
        flopy.mf6.ModflowChfchd(chf, stress_period_data=[(0, h)])
    else:
        flopy.mf6.ModflowChfflw(chf, stress_period_data=[(0, q)])
    flopy.mf6.ModflowChfoc(
        chf, budget_filerecord="chf.bud", saverecord=[("BUDGET", "ALL")]
    )

    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=1, top=-1.0, botm=-10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    if name == "chfchd":
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 0), -q)])
    else:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 0.0)])
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")]
    )

    sim.register_ims_package(ims, ["chf", "gwf"])
    flopy.mf6.ModflowChfgwf(
        sim,
        exgtype="CHF6-GWF6",
        nexg=1,
        exgmnamea="chf",
        exgmnameb="gwf",
        fixed_conductance=True,
        exchangedata=[((0,), (0, 0, 0), cond, 1.0)],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    if name == "chfchd":
        # the reach's CHD supplies the water pumped from the aquifer
        fpth = test.workspace / "chf.bud"
        expected = q
    else:
        # the aquifer's CHD removes the water flowing into the reach
        fpth = test.workspace / "gwf.cbc"
        expected = -q
    bud = flopy.utils.CellBudgetFile(fpth, precision="double")
    qchd = bud.get_data(text="CHD")[-1]["q"][0]
    assert np.isclose(qchd, expected), (qchd, expected)


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
