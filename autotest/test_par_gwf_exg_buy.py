"""
Two GWF models on different processes, joined by a GWF-GWF exchange.
The simulation should fail with an error when the buoyancy package is
in only one model, in both with XT3D on the exchange, or in both with
different settings.
"""

import flopy
import pytest
from framework import TestFramework

cases = {
    "par-exg-buy-m1": "Buoyancy package should be enabled/disabled simultaneously",
    "par-exg-buy-xt3d": "Connecting models with BUY package not allowed with XT3D",
    "par-exg-buy-drhodc": "Buoyancy packages in model",
}
nrow, ncol = 1, 3


def add_model(sim, name, drhodc=None):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, top=0.0, botm=-10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    if drhodc is not None:
        flopy.mf6.ModflowGwfbuy(gwf, packagedata=[(0, drhodc, 0.0, "none", "conc")])
    return gwf


def build_models(name, test):
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowUtlhpc(sim, partitions=[("gwf1", 0), ("gwf2", 1)])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    xt3d = name.endswith("xt3d")
    drhodc2 = {"m1": None, "xt3d": 0.0, "drhodc": 0.7}[name.split("-")[-1]]
    gwf1 = add_model(sim, "gwf1", drhodc=0.0)
    gwf2 = add_model(sim, "gwf2", drhodc=drhodc2)
    flopy.mf6.ModflowGwfchd(gwf1, stress_period_data=[[(0, 0, 0), 1.0]])
    flopy.mf6.ModflowGwfchd(gwf2, stress_period_data=[[(0, 0, ncol - 1), 0.0]])
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        exgmnamea=gwf1.name,
        exgmnameb=gwf2.name,
        xt3d=xt3d,
        auxiliary=["ANGLDEGX"],
        nexg=1,
        exchangedata=[[(0, 0, ncol - 1), (0, 0, 0), 1, 0.5, 0.5, 1.0, 0.0]],
    )
    return sim, None


def check_output(name, test):
    lst = "".join(f.read_text() for f in test.workspace.glob("mfsim*.lst"))
    assert cases[name] in lst


@pytest.mark.parallel
@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(name, t),
        check=lambda t: check_output(name, t),
        parallel=True,
        ncpus=2,
        xfail=True,
    )
    test.run()
