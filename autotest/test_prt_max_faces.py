"""
A PRT model's grid cells may have at most 30 lateral faces. A DISV
grid with a cell that has more is an error describing the face limit.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

cases = ["prt-maxfaces"]
nvert = 31


def build_models(idx, test):
    name = test.name
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    sim = flopy.mf6.MFSimulation(
        sim_name=name, sim_ws=test.workspace, exe_name=test.targets["mf6"]
    )
    flopy.mf6.ModflowTdis(sim)

    theta = np.linspace(0.0, 2.0 * np.pi, nvert, endpoint=False)
    vertices = [[i, np.cos(-t), np.sin(-t)] for i, t in enumerate(theta)]
    cell2d = [[0, 0.0, 0.0, nvert, *range(nvert)]]
    disv = {
        "nlay": 1,
        "ncpl": 1,
        "nvert": nvert,
        "top": 1.0,
        "botm": [0.0],
        "vertices": vertices,
        "cell2d": cell2d,
    }

    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{gwf_name}.ims")
    sim.register_solution_package(ims, [gwf_name])
    flopy.mf6.ModflowGwfdisv(gwf, **disv)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)

    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdisv(prt, **disv)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (0, 0), 0.0, 0.0, 0.5)],
        perioddata={0: ["FIRST"]},
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])

    flopy.mf6.ModflowGwfprt(
        sim, exgtype="GWF6-PRT6", exgmnamea=gwf_name, exgmnameb=prt_name
    )
    return sim


def check_output(idx, test):
    out = " ".join(line.strip() for line in test.buffs[0])
    assert "at most 30 lateral faces" in out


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
