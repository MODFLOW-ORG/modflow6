"""
Test local x and y release point coordinates in the PRT PRP package.

With LOCAL_XY, x and y are scaled to the unit interval across the cell's
bounding box, 0 at the west and south and 1 at the east and north. On a
DISV grid the box is then shrunk onto the cell, along lines from the
cell's centroid, so all points are in the cell. A rectangular cell is
its own bounding box, with or without a vertex partway along a side.

With LOCAL_XY_OFFSET, x and y are offsets from the cell center, which
for DISV is the user-specified cell center.

Local coordinates are relative to the cell, so the grid's origin and
rotation don't affect where particles are released. Release positions
are reported in model coordinates.

Release points are checked in model coordinates, by default when the
points are read, or at each release with the lazy method.

Error cases: both options at once, local coordinates out of range, and
an offset which puts the release point outside the cell.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = [
    "prtlxy_dis",
    "prtlxy_dislazy",
    "prtlxy_disoff",
    "prtlxy_disoffout",
    "prtlxy_disv",
    "prtlxy_disvlazy",
    "prtlxy_disvq",
    "prtlxy_disvoff",
    "prtlxy_both",
    "prtlxy_disrng",
]
xfail = {
    "prtlxy_disoffout": "release point (x=",
    "prtlxy_both": "may not both be specified",
    "prtlxy_disrng": "Local y coordinate must fall in the interval [0, 1]",
}

top, botm = 1.0, [0.0]
z = 0.5
georef = {"xorigin": 100.0, "yorigin": 200.0, "angrot": 30.0}

# DIS, non-uniform spacing. Rows run north to south.
delr = [1.0, 2.0, 4.0]
delc = [3.0, 5.0]

# DISV grids, cells clockwise. A 10x10 square cut into a pentagon and a
# triangle, and a quad-refined grid: a 10x10 square with two 5x5 squares
# on its east side, which add a vertex partway along the square's east side.
grids = {
    "pent": (
        [
            (0, 0.0, 0.0),
            (1, 0.0, 10.0),
            (2, 6.0, 10.0),
            (3, 10.0, 4.0),
            (4, 10.0, 0.0),
            (5, 10.0, 10.0),
        ],
        [[0, 1, 2, 3, 4], [2, 5, 3]],
    ),
    "quad": (
        [
            (0, 0.0, 0.0),
            (1, 0.0, 10.0),
            (2, 10.0, 10.0),
            (3, 10.0, 5.0),
            (4, 10.0, 0.0),
            (5, 15.0, 10.0),
            (6, 15.0, 5.0),
            (7, 15.0, 0.0),
        ],
        [[0, 1, 2, 3, 4], [2, 5, 6, 3], [3, 6, 7, 4]],
    ),
}


def get_grid(name):
    return grids["quad" if name.endswith("q") else "pent"]


def cell_center(vertices, iverts):
    """Vertex average, deliberately not the area centroid."""
    return np.mean([vertices[i][1:] for i in iverts], axis=0)


def releases(name):
    """Release points (cellid, local x, local y) and expected model x, y."""
    if name in ["prtlxy_dis", "prtlxy_dislazy", "prtlxy_both"]:
        # cell (row 1, col 2) spans x [3, 7], y [0, 5]
        return [
            ((0, 1, 2), 0.25, 0.6, (4.0, 3.0)),
            ((0, 1, 2), 0.0, 0.0, (3.0, 0.0)),
            ((0, 1, 2), 1.0, 1.0, (7.0, 5.0)),
            ((0, 0, 0), 0.5, 0.5, (0.5, 6.5)),
        ]
    if name == "prtlxy_disoff":
        # cell (row 1, col 2) center (5, 2.5)
        return [
            ((0, 1, 2), -1.0, 2.0, (4.0, 4.5)),
            ((0, 0, 1), 0.0, 0.0, (2.0, 6.5)),
        ]
    if name == "prtlxy_disoffout":
        return [((0, 1, 2), 3.0, 0.0, None)]
    if name == "prtlxy_disrng":
        return [((0, 1, 2), 0.5, 1.5, None)]
    if name in ["prtlxy_disv", "prtlxy_disvlazy"]:
        # pentagon centroid, and where the line from it to the
        # box's northeast corner meets the slanted face, 3x + 2y = 38
        cx, cy = 4.5, 50.5 / 11.0
        t = (38.0 - 3.0 * cx - 2.0 * cy) / (3.0 * (10.0 - cx) + 2.0 * (10.0 - cy))
        px, py = cx + t * (10.0 - cx), cy + t * (10.0 - cy)
        return [
            # points where the box touches the pentagon don't move
            ((0, 0), 0.0, 0.0, (0.0, 0.0)),
            ((0, 0), 0.0, 1.0, (0.0, 10.0)),
            ((0, 0), 0.6, 1.0, (6.0, 10.0)),
            ((0, 0), 1.0, 0.4, (10.0, 4.0)),
            ((0, 0), cx / 10.0, cy / 10.0, (cx, cy)),
            ((0, 0), 1.0, 1.0, (px, py)),
            # halfway from the centroid to the corner
            (
                (0, 0),
                (cx + 10.0) / 20,
                (cy + 10.0) / 20,
                ((cx + px) / 2, (cy + py) / 2),
            ),
            # triangle, centroid (26 / 3, 8), box x [6, 10], y [4, 10]
            ((0, 1), 0.0, 0.0, (8.0, 7.0)),
            ((0, 1), 0.5, 0.5, (8.5, 7.75)),
            ((0, 1), 1.0, 1.0, (10.0, 10.0)),
        ]
    if name == "prtlxy_disvq":
        return [
            ((0, 0), 0.0, 0.0, (0.0, 0.0)),
            ((0, 0), 1.0, 1.0, (10.0, 10.0)),
            ((0, 0), 1.0, 0.75, (10.0, 7.5)),
            ((0, 0), 0.25, 0.6, (2.5, 6.0)),
            ((0, 1), 0.5, 0.5, (12.5, 7.5)),
            ((0, 2), 0.2, 1.0, (11.0, 5.0)),
        ]
    if name == "prtlxy_disvoff":
        vertices, cells = get_grid(name)
        pts = [(0, 1.0, -2.0), (1, 0.0, 0.0)]
        return [
            ((0, ic), x, y, tuple(cell_center(vertices, cells[ic]) + (x, y)))
            for ic, x, y in pts
        ]


def build_models(test):
    name = test.name
    disv = "disv" in name
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])

    def add_dis(model):
        if disv:
            vertices, cells = get_grid(name)
            cell2d = [
                [ic, *cell_center(vertices, iv), len(iv), *iv]
                for ic, iv in enumerate(cells)
            ]
            flopy.mf6.ModflowGwfdisv(
                model,
                nlay=1,
                ncpl=len(cells),
                nvert=len(vertices),
                top=top,
                botm=botm,
                vertices=vertices,
                cell2d=cell2d,
                **georef,
            )
        else:
            flopy.mf6.ModflowGwfdis(
                model,
                nlay=1,
                nrow=len(delc),
                ncol=len(delr),
                delr=delr,
                delc=delc,
                top=top,
                botm=botm,
                **georef,
            )

    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_dis(gwf)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.bud", saverecord=[])
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_solution_package(ims, [gwf.name])

    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    add_dis(prt)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    options = {}
    if "off" in name:
        options["local_xy_offset"] = True
    else:
        options["local_xy"] = True
    if name == "prtlxy_both":
        options["local_xy_offset"] = True
    if "lazy" in name:
        options["coordinate_check_method"] = "lazy"
    pts = releases(name)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(pts),
        packagedata=[[i, *cid, x, y, z] for i, (cid, x, y, _) in enumerate(pts)],
        perioddata={0: [("FIRST",)]},
        **options,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgmnamea=gwf.name, exgmnameb=prt.name)
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    return sim


def check_output(test):
    name = test.name
    if name in xfail:
        assert any(xfail[name] in line for line in test.buffs[0])
        return
    pls = pd.read_csv(test.workspace / "prt.trk.csv")
    rel = pls[pls.ireason == 0].sort_values("irpt")
    expected = np.array([e for *_, e in releases(name)])
    assert np.allclose(rel[["x", "y"]].to_numpy(), expected)
    assert np.allclose(rel.z, z)


@pytest.mark.parametrize("name", cases)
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
