"""
An IFLOWFACE value must be -2 (bottom), -1 (top), 0 (none) or the
number of one of the cell's lateral faces. Any other value is an
error naming the package and cell.
"""

import flopy
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

cases = {"prt-ifbad-5": 5, "prt-ifbad-n3": -3, "prt-ifbad-7": 7}
ncol = 3


def build_models(idx, test):
    name = test.name
    iflowface = list(cases.values())[idx]
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    sim = flopy.mf6.MFSimulation(
        sim_name=name, sim_ws=test.workspace, exe_name=test.targets["mf6"]
    )
    flopy.mf6.ModflowTdis(sim)

    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{gwf_name}.ims")
    sim.register_solution_package(ims, [gwf_name])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf,
        pname="chd-1",
        auxiliary=["IFLOWFACE"],
        stress_period_data=[[(0, 0, 0), 1.0, 0], [(0, 0, ncol - 1), 0.5, iflowface]],
    )

    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=1, ncol=ncol, top=1.0, botm=0.0)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (0, 0, 0), 0.5, 0.5, 0.5)],
        perioddata={0: ["FIRST"]},
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])

    flopy.mf6.ModflowGwfprt(
        sim, exgtype="GWF6-PRT6", exgmnamea=gwf_name, exgmnameb=prt_name
    )
    return sim


def check_output(idx, test):
    assert any(
        "IFLOWFACE" in line and "CHD-1" in line and "(1,1,3)" in line
        for line in test.buffs[0]
    )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
        xfail=True,
    )
    test.run()
