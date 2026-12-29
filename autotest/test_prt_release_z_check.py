"""
Release point z coordinates must fall within the release cell's
top and bottom, not just within the grid's. A point inside the
grid but above or below its cell is an error. A point on the
cell's top or bottom, or outside it by less than a small fraction
of the cell's thickness, is accepted.
"""

import flopy
import pytest
from framework import TestFramework

# cases: (layer, z) for one release point in a two-layer grid
# with layer 1 spanning z [1, 2] and layer 2 spanning z [0, 1]
cases = {
    "prtzchk_above": (1, 1.5),
    "prtzchk_below": (0, 0.5),
    "prtzchk_beyond": (1, 1.0 + 1e-6),
    "prtzchk_faces": None,
}
xfail = {
    "prtzchk_above": "is above the top of cell",
    "prtzchk_below": "is below the bottom of cell",
    "prtzchk_beyond": "is above the top of cell",
}


def build_models(test):
    name = test.name
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    # write enough digits for the offsets from cell faces
    sim.float_precision = 17
    sim.float_characters = 25
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    dis = {
        "nlay": 2,
        "nrow": 1,
        "ncol": 2,
        "delr": 1.0,
        "delc": 1.0,
        "top": 2.0,
        "botm": [1.0, 0.0],
    }

    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=2.0)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 2.0]])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.bud", saverecord=[])
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_solution_package(ims, [gwf.name])

    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowGwfdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    if name == "prtzchk_faces":
        eps = 1e-9
        pts = [
            (0, 2.0),
            (0, 1.0),
            (1, 1.0),
            (1, 0.0),
            (0, 2.0 + eps),
            (0, 1.0 - eps),
            (1, 1.0 + eps),
            (1, 0.0 - eps),
        ]
    else:
        pts = [cases[name]]
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(pts),
        packagedata=[[i, k, 0, 0, 0.5, 0.5, z] for i, (k, z) in enumerate(pts)],
        perioddata={0: [("FIRST",)]},
    )
    flopy.mf6.ModflowPrtoc(prt)
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgmnamea=gwf.name, exgmnameb=prt.name)
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    return sim


def check_output(test):
    name = test.name
    if name in xfail:
        assert any(xfail[name] in line for line in test.buffs[0])


@pytest.mark.parametrize("name", cases.keys())
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=build_models,
        check=check_output,
        targets=targets,
        xfail=name in xfail,
    )
    test.run()
