"""
Two GWF models joined by a GWF-GWF exchange, with the buoyancy
package in only one of them. The simulation should fail with an
error, whichever model has the package.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["exg-buy-m1", "exg-buy-m2"]
nrow, ncol = 1, 3
errmsg = "Buoyancy package should be enabled/disabled simultaneously"


def add_model(sim, name, buy):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, top=0.0, botm=-10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    if buy:
        flopy.mf6.ModflowGwfbuy(gwf, packagedata=[(0, 0.0, 0.0, "none", "conc")])
    return gwf


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf1 = add_model(sim, "gwf1", buy=name.endswith("m1"))
    gwf2 = add_model(sim, "gwf2", buy=name.endswith("m2"))
    flopy.mf6.ModflowGwfchd(gwf1, stress_period_data=[[(0, 0, 0), 1.0]])
    flopy.mf6.ModflowGwfchd(gwf2, stress_period_data=[[(0, 0, ncol - 1), 0.0]])
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        exgmnamea=gwf1.name,
        exgmnameb=gwf2.name,
        nexg=1,
        exchangedata=[[(0, 0, ncol - 1), (0, 0, 0), 1, 0.5, 0.5, 1.0]],
    )
    return sim, None


def check_output(idx, test):
    assert errmsg in (test.workspace / "mfsim.lst").read_text()


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        xfail=True,
    )
    test.run()
