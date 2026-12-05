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
used there: the diagonal is an internal edge between its subcells, and
its lateral faces are chosen in the ternary solve, not by the tie-break.

The ternary method's tie-break is between a lateral face and the top or
bottom, so test_ternary_edge aims particles at the edge where a cell's
side face meets its bottom. Flow is uniform, down and to the right, with
every cell a CHD at exactly linear heads. The vertical gradient differs
from the horizontal one, so the two travel times come from different
arithmetic and differ in the last few bits. Within roundoff, the tie
goes to the lateral face, so every particle passes through the right
neighbor in zero time, then down into the cell below it.

test_ternary_corner aims ternary particles at a cell's corner, where a
subcell's cell face meets the internal edge to the next subcell. Flow is
uniform along (1, -2) on a uniform grid, every cell a CHD at exactly
linear heads, so every cell is the same in exact math. In each interior
cell a particle released in the right subcell, at an exactly
representable point, heads for the cell's lower-right corner, where the
subcell's cell face meets its internal edge. The crossing point computed
on the cell face lands a few bits past the corner or short of it,
depending on the cell. Within roundoff, the crossing counts as on the
cell face, so every particle passes through the right neighbor in zero
time, then down into the diagonal cell.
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


# ternary case: a 4-layer, 3-row, 6-column DISV grid of unit cells
TERN_SHAPE = (4, 3, 6)  # nlay, nrow, ncol
TERN_TOP, TERN_BOTM = 4.0, [3.0, 2.0, 1.0, 0.0]
GRAD_X, GRAD_Z = 1.0, 1.3  # head falls to the right and downward
# release cell: layer 2, middle row, column 3 (x 2..3, z 2..3); particles
# start on the line that reaches its right face (x=3) and its bottom (z=2)
# at the same time, (3 - x) / GRAD_X == (z - 2) / GRAD_Z
TERN_D = [i / 40 for i in range(1, 20)]
TERN_POINTS = [(3.0 - d, 1.5, round(2.0 + GRAD_Z / GRAD_X * d, 12)) for d in TERN_D]
TERN_EDGE = (3.0, 2.0)  # x, z
# 1-based cell numbers: release, right neighbor, below, below the right
TERN_RELEASE, TERN_RIGHT, TERN_BELOW, TERN_DIAGONAL = 27, 28, 45, 46


def ternary_head(k, i, j):
    zc = (TERN_BOTM[k] + ([TERN_TOP] + TERN_BOTM)[k]) / 2
    return 10.0 - GRAD_X * (j + 0.5) + GRAD_Z * zc


def ternary_disv():
    nlay, nrow, ncol = TERN_SHAPE
    return get_disv_kwargs(nlay, nrow, ncol, 1.0, 1.0, TERN_TOP, TERN_BOTM)


def ternary_tdis(sim):
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])


def run_ternary_gwf(ws, mf6):
    nlay, nrow, ncol = TERN_SHAPE
    sim = flopy.mf6.MFSimulation(sim_name="gwf", exe_name=mf6, sim_ws=ws)
    ternary_tdis(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, **ternary_disv())
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=0, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    # every cell a CHD, so the heads are exactly linear and the flow
    # uniform to roundoff, with no solver tolerance in it
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [(k, i * ncol + j), ternary_head(k, i, j)]
            for k in range(nlay)
            for i in range(nrow)
            for j in range(ncol)
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="gwf.bud",
        head_filerecord="gwf.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim)
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


def run_ternary_prt(ws, gwf_ws, mf6):
    ncol = TERN_SHAPE[2]
    sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=ws)
    ternary_tdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdisv(prt, **ternary_disv())
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename="prt.prp",
        nreleasepts=len(TERN_POINTS),
        packagedata=[
            [i, (1, ncol + 2), x, y, z] for i, (x, y, z) in enumerate(TERN_POINTS)
        ],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dev_forceternary=True,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=["prt.trk.csv"])
    gwf_ws = Path(gwf_ws).absolute()
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / "gwf.hds"),
            ("GWFBUDGET", gwf_ws / "gwf.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


@pytest.mark.developmode
def test_ternary_edge(function_tmpdir, targets):
    mf6 = targets["mf6"]
    gwf_ws = function_tmpdir / "gwf"
    prt_ws = function_tmpdir / "prt"
    run_ternary_gwf(gwf_ws, mf6)
    run_ternary_prt(prt_ws, gwf_ws, mf6)

    trk = pd.read_csv(prt_ws / "prt.trk.csv")
    assert trk.irpt.nunique() == len(TERN_POINTS)
    went_down = []
    for irpt, ptrk in trk.groupby("irpt"):
        ptrk = ptrk.reset_index(drop=True)
        assert (np.diff(ptrk.t) >= 0).all(), f"times decrease:\n{ptrk}"
        exits = ptrk[ptrk.ireason == EXIT].reset_index(drop=True)
        first, second, third = exits.iloc[0], exits.iloc[1], exits.iloc[2]
        # premise: the particle leaves the release cell at the edge
        assert first.icell == TERN_RELEASE, ptrk.head(4)
        assert np.allclose([first.x, first.z], TERN_EDGE, rtol=0, atol=1e-12), (
            f"particle {irpt} doesn't reach the edge:\n{ptrk.head(4)}"
        )
        # it crosses a neighbor at the edge, then enters the cell below
        # the right neighbor (the ternary method nudges particles about
        # 1e-11 inside a subcell, so the position check is looser here)
        assert np.allclose([second.x, second.z], TERN_EDGE, rtol=0, atol=1e-10), (
            ptrk.head(4)
        )
        assert third.icell == TERN_DIAGONAL, ptrk.head(5)
        if second.icell != TERN_RIGHT:
            assert second.icell == TERN_BELOW, ptrk.head(4)
            went_down.append(irpt)
    assert not went_down, (
        f"particles {went_down} went through the cell below (cell {TERN_BELOW}) "
        f"instead of the right neighbor (cell {TERN_RIGHT}) at an edge tie"
    )


CORNER_N = 8
CORNER_DIR = (1.0, 2.0)  # flow along (1, -2)
CORNER_S = 0.0625  # release at the corner - s * (1, -2), in the right subcell


def corner_disv():
    return get_disv_kwargs(1, CORNER_N, CORNER_N, 1.0, 1.0, top, botm)


def corner_points():
    a, b = CORNER_DIR
    pts = []
    for i in range(1, CORNER_N - 2):
        for j in range(1, CORNER_N - 2):
            x, y = j + 1.0, CORNER_N - i - 1.0  # lower-right corner of (i, j)
            pts.append((i, j, x - CORNER_S * a, y + CORNER_S * b))
    return pts


def run_corner_gwf(ws, mf6):
    a, b = CORNER_DIR
    sim = flopy.mf6.MFSimulation(sim_name="gwf", exe_name=mf6, sim_ws=ws)
    ternary_tdis(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, **corner_disv())
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=0, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [
                (0, i * CORNER_N + j),
                10.0 - 0.1 * (a * (j + 0.5) - b * (CORNER_N - i - 0.5)),
            ]
            for i in range(CORNER_N)
            for j in range(CORNER_N)
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="gwf.bud",
        head_filerecord="gwf.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim)
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


def run_corner_prt(ws, gwf_ws, mf6, pts):
    sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=ws)
    sim.simulation_data.float_precision = 17
    sim.simulation_data.float_characters = 26
    ternary_tdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdisv(prt, **corner_disv())
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename="prt.prp",
        nreleasepts=len(pts),
        packagedata=[
            [k, (0, i * CORNER_N + j), x, y, 0.5] for k, (i, j, x, y) in enumerate(pts)
        ],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dev_forceternary=True,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=["prt.trk.csv"])
    gwf_ws = Path(gwf_ws).absolute()
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / "gwf.hds"),
            ("GWFBUDGET", gwf_ws / "gwf.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


@pytest.mark.developmode
def test_ternary_corner(function_tmpdir, targets):
    mf6 = targets["mf6"]
    gwf_ws = function_tmpdir / "gwf"
    prt_ws = function_tmpdir / "prt"
    pts = corner_points()
    run_corner_gwf(gwf_ws, mf6)
    run_corner_prt(prt_ws, gwf_ws, mf6, pts)

    trk = pd.read_csv(prt_ws / "prt.trk.csv")
    assert trk.irpt.nunique() == len(pts)
    went_down = []
    for k, (i, j, x, y) in enumerate(pts):
        ptrk = trk[trk.irpt == k + 1].reset_index(drop=True)
        assert (np.diff(ptrk.t) >= 0).all(), f"times decrease:\n{ptrk}"
        exits = ptrk[ptrk.ireason == EXIT].reset_index(drop=True)
        start = i * CORNER_N + j + 1
        right, below, diagonal = start + 1, start + CORNER_N, start + CORNER_N + 1
        first, second, third = exits.iloc[0], exits.iloc[1], exits.iloc[2]
        corner = (j + 1.0, CORNER_N - i - 1.0)
        # premise: the particle leaves the release cell at the corner
        assert first.icell == start, ptrk.head(4)
        assert np.allclose([first.x, first.y], corner, rtol=0, atol=1e-10), (
            f"particle {k + 1} doesn't reach the corner:\n{ptrk.head(4)}"
        )
        # it crosses a neighbor at the corner, then enters the diagonal cell
        assert third.icell == diagonal, ptrk.head(5)
        if second.icell != right:
            assert second.icell == below, ptrk.head(4)
            went_down.append(k + 1)
    assert not went_down, (
        f"particles {went_down} went through the cell below instead of "
        "the right neighbor at a corner tie"
    )
