"""
Ternary particles released on or within roundoff of the edges between
triangular subcells, on a grid of regular hexagons.

The ternary method splits each cell into triangles, one per face, meeting
at the cell centroid. A particle released on an edge from the centroid to
a vertex is in both triangles sharing it, but roundoff can put it just
outside both. It should still be placed in one of them and tracked.

Release points are at each cell center and partway from the center to
each vertex. Flow is uniform along x.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtinitsc"
cases = [simname]
nrow = ncol = 6
porosity = 0.1


def hexagons():
    """Pointy-top unit hexagons, offset rows, vertices clockwise."""
    cells = []
    for r in range(nrow):
        for q in range(ncol):
            cx, cy = np.sqrt(3.0) * (q + 0.5 * (r % 2)), 1.5 * r
            ang = np.radians(90 - 60 * np.arange(6))
            cells.append(list(zip(cx + np.cos(ang), cy + np.sin(ang))))
    return cells


def disv_kwargs(cells):
    index, verts, cell2d = {}, [], []
    for ic, c in enumerate(cells):
        ivs = []
        for x, y in c:
            k = (round(x, 9), round(y, 9))
            if k not in index:
                index[k] = len(verts)
                verts.append([len(verts), x, y])
            ivs.append(index[k])
        xc, yc = np.mean(c, axis=0)
        cell2d.append([ic, xc, yc, len(ivs), *ivs])
    return dict(
        nlay=1,
        ncpl=len(cells),
        nvert=len(verts),
        top=1.0,
        botm=[0.0],
        vertices=verts,
        cell2d=cell2d,
    )


def release_points(cells):
    pts = []
    for ic, c in enumerate(cells):
        ctr = np.mean(c, axis=0)
        pts.append((ic, *ctr))
        for v in c:
            for f in (0.25, 0.5, 0.75):
                pts.append((ic, *(ctr + f * (np.array(v) - ctr))))
    return pts


def build_models(test):
    mf6 = test.targets["mf6"]
    cells = hexagons()
    kw = disv_kwargs(cells)

    gwf_sim = flopy.mf6.MFSimulation(
        sim_name=test.name, exe_name=mf6, sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(gwf_sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwfname = get_model_name(test.name, "gwf")
    gwf = flopy.mf6.ModflowGwf(gwf_sim, modelname=gwfname, save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    chd = [[(0, ic), 20.0 - xc] for ic, xc, yc, *_ in kw["cell2d"]]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(gwf_sim)

    prt_ws = Path(test.workspace) / "prt"
    prt_sim = flopy.mf6.MFSimulation(sim_name=test.name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(prt_sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    prtname = get_model_name(test.name, "prt")
    prt = flopy.mf6.ModflowPrt(prt_sim, modelname=prtname)
    flopy.mf6.ModflowPrtdisv(prt, **kw)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    pts = release_points(cells)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=len(pts),
        packagedata=[[k, (0, ic), x, y, 0.5] for k, (ic, x, y) in enumerate(pts)],
        perioddata={0: [("FIRST",)]},
        dev_forceternary=True,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=[f"{prtname}.trk.csv"])
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", Path(test.workspace) / f"{gwfname}.hds"),
            ("GWFBUDGET", Path(test.workspace) / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(prt_sim, pname="ems", filename=f"{prtname}.ems")
    prt_sim.register_solution_package(ems, [prt.name])
    return gwf_sim, prt_sim


def check_output(test):
    prtname = get_model_name(test.name, "prt")
    trk = pd.read_csv(Path(test.workspace) / "prt" / f"{prtname}.trk.csv")
    # every particle is released and moves on from its release point
    assert trk.irpt.nunique() == len(release_points(hexagons()))
    assert (trk.groupby("irpt").size() > 1).all()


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
