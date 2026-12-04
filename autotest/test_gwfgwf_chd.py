"""
Test CHD budget totals at a constant-head cell with GWF-GWF
exchange connections carrying flow in opposite directions.

One row of three cells: a well injecting in the first, a CHD in
the second, a well extracting in the third. Water flows into the
CHD cell from the first cell and out of it to the third.

Model "whole" has all three cells. In the split version, model
"chd" has the CHD cell only, and model "wel" has the two well
cells, with the middle cell inactive. The CHD cell's connections
to the well cells are exchange connections.

The CHD IN and OUT totals in the list budget are the same in the
split and whole versions: IN is the extracting well's rate and
OUT the injecting well's rate.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["gwfgwfchd"]
qin, qout = 1.0, 0.5


def add_model(sim, name, idomain, chd, wel):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=len(idomain), top=1.0, botm=0.0, idomain=idomain
    )
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    if wel:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(
        gwf,
        budgetcsv_filerecord=f"{name}.bud.csv",
        printrecord=[("BUDGET", "ALL")],
    )
    return gwf


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(
        sim_name=cases[idx], exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, inner_dvclose=1e-10, outer_dvclose=1e-10)
    wel = [[(0, 0, 0), qin], [(0, 0, 2), -qout]]
    chd = [[(0, 0, 1), 1.0]]
    add_model(sim, "whole", [1, 1, 1], chd, wel)
    add_model(sim, "chd", [1], [[(0, 0, 0), 1.0]], None)
    add_model(sim, "wel", [1, 0, 1], None, wel)
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgmnamea="chd",
        exgmnameb="wel",
        nexg=2,
        exchangedata=[
            [(0, 0, 0), (0, 0, 0), 1, 0.5, 0.5, 1.0],
            [(0, 0, 0), (0, 0, 2), 1, 0.5, 0.5, 1.0],
        ],
    )
    return sim, None


def check_output(idx, test):
    sim = test.sims[0]
    for name in ("whole", "chd"):
        bud = sim.get_model(name).output.budgetcsv().data
        chdin = bud["CHD(CHD_0)_IN"][-1]
        chdout = bud["CHD(CHD_0)_OUT"][-1]
        assert np.isclose(chdin, qout), (name, chdin)
        assert np.isclose(chdout, qin), (name, chdout)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
    )
    test.run()
