"""
Particles aimed exactly at a cell corner.

Flow runs corner to corner across a square grid, symmetric about the
diagonal through the release cell's corners. Particles released on that
diagonal reach the cell's downstream corner, where they exit through two
faces at the same time. The two exit times are computed from different
velocity components, though, and differ in the last few bits, in a
direction that depends on the release point and on the compiler and its
flags. Within roundoff, the tie goes to the first direction, x, so every
particle passes through the x neighbor in zero time, then on into the
diagonal neighbor. Before, roundoff picked the neighbor, and builds went
through different cells.

The release points are typed decimals like (0.4, 9.6), so they lie on the
diagonal only to within roundoff, as a user's would. Each case runs on a
DIS grid and a DISV grid with Pollock's method. The ternary method isn't
included: the diagonal is an internal edge between its subcells, and its
lateral faces are chosen in the ternary solve, not by the tie-break.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "ctie"
nrow = ncol = 10
top, botm = 1.0, [0.0]
porosity = 0.1
GRIDS = ["dis", "disv"]
cases = [f"{simname}_{grid}" for grid in GRIDS]

# release points on the diagonal x + y = 10 through cell 1 (row 0, col 0)
RELEASE_POINTS = [(i / 20, 10 - i / 20, 0.5) for i in range(1, 20)]
CORNER = (1.0, 9.0)
RELEASE_CELL, X_NEIGHBOR, Y_NEIGHBOR, DIAGONAL = 1, 2, 11, 12

RELEASE, EXIT = 0, 1


def add_dis(model, grid):
    gwf = isinstance(model, flopy.mf6.ModflowGwf)
    if grid == "dis":
        cls = flopy.mf6.ModflowGwfdis if gwf else flopy.mf6.ModflowPrtdis
        cls(
            model,
            nlay=1,
            nrow=nrow,
            ncol=ncol,
            delr=1.0,
            delc=1.0,
            top=top,
            botm=botm,
        )
    else:
        cls = flopy.mf6.ModflowGwfdisv if gwf else flopy.mf6.ModflowPrtdisv
        cls(
            model,
            **get_disv_kwargs(
                nlay=1,
                nrow=nrow,
                ncol=ncol,
                delr=1.0,
                delc=1.0,
                tp=top,
                botm=botm,
            ),
        )


def cellid(grid, i, j):
    return (0, i, j) if grid == "dis" else (0, i * ncol + j)


def tdis(sim):
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])


def build_gwf_sim(name, ws, mf6, grid):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    tdis(sim)
    gwfname = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname, save_flows=True)
    add_dis(gwf, grid)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [cellid(grid, 0, 0), top],
            [cellid(grid, nrow - 1, ncol - 1), 0.0],
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim)
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6, grid):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    tdis(sim)
    prtname = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prtname)
    add_dis(prt, grid)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=len(RELEASE_POINTS),
        packagedata=[
            [i, cellid(grid, 0, 0), x, y, z]
            for i, (x, y, z) in enumerate(RELEASE_POINTS)
        ],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=[f"{prtname}.trk.csv"])
    gwfname = get_model_name(name, "gwf")
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", Path(gwf_ws) / f"{gwfname}.hds"),
            ("GWFBUDGET", Path(gwf_ws) / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{prtname}.ems")
    sim.register_solution_package(ems, [prt.name])
    return sim


def build_models(test, grid):
    mf6 = test.targets["mf6"]
    gwf_sim = build_gwf_sim(test.name, test.workspace, mf6, grid)
    prt_sim = build_prt_sim(
        test.name, test.workspace, test.workspace / "prt", mf6, grid
    )
    return gwf_sim, prt_sim


def check_output(test):
    prtname = get_model_name(test.name, "prt")
    trk = pd.read_csv(test.workspace / "prt" / f"{prtname}.trk.csv")
    assert trk.irpt.nunique() == len(RELEASE_POINTS)
    took_y = []
    for irpt, ptrk in trk.groupby("irpt"):
        ptrk = ptrk.reset_index(drop=True)
        assert (np.diff(ptrk.t) >= 0).all(), f"times decrease:\n{ptrk}"
        exits = ptrk[ptrk.ireason == EXIT].reset_index(drop=True)
        first, second, third = exits.iloc[0], exits.iloc[1], exits.iloc[2]
        # premise: the particle leaves the release cell at its corner
        assert first.icell == RELEASE_CELL, ptrk.head(4)
        assert np.allclose([first.x, first.y], CORNER, rtol=0, atol=1e-12), (
            f"particle {irpt} doesn't reach the corner:\n{ptrk.head(4)}"
        )
        # it crosses a neighbor at the corner, then enters the diagonal
        # cell (the crossing takes exactly zero time only with the fix
        # for zero-length exits, so don't check the time here)
        assert np.allclose([second.x, second.y], CORNER, rtol=0, atol=1e-12), ptrk.head(
            4
        )
        assert third.icell == DIAGONAL, ptrk.head(5)
        if second.icell != X_NEIGHBOR:
            assert second.icell == Y_NEIGHBOR, ptrk.head(4)
            took_y.append(irpt)
    assert not took_y, (
        f"particles {took_y} went through the y neighbor (cell {Y_NEIGHBOR}) "
        f"instead of the x neighbor (cell {X_NEIGHBOR}) at a corner tie"
    )


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    grid = name.split("_")[1]
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(t, grid),
        check=check_output,
        targets=targets,
        compare=None,
    )
    test.run()
