"""
Ternary particles released on the edges between a cell's triangular
subcells, in uniform flow on a grid of square cells.

A particle on the edge from a cell's center to a vertex, between two
subcells, starts in the subcell on the left looking from the center
toward the vertex. With vertices listed clockwise, that subcell's face
on the cell boundary ends at the vertex.

test_spoke releases particles on the edge from each cell's center to its
lower-right vertex, with flow along that edge. Each starts in the right
subcell, so it reaches the vertex in that subcell, passes through the
right neighbor in zero time, then into the diagonal cell, which it enters
at a vertex. The same holds there, so every particle runs down a chain of
cells to the grid's edge, through the right neighbor at each vertex. The
cells are 0.7 on a side, so release points and vertices are not exactly
representable.

test_center releases particles at cell centers, with flow toward one of
the cell's vertices. A particle at the center starts in the subcell the
velocity points into, on the edge toward the vertex, so the left rule
picks the subcell and the neighbor the particle passes through.
"""

import flopy
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs

N = 10
porosity = 0.1


def run_sims(ws, mf6, d, flow, pts):
    """Uniform flow along `flow` on an N x N grid of d x d cells, every
    cell a CHD; particles released at `pts`, (cell, x, y)."""
    kw = get_disv_kwargs(1, N, N, d, d, 1.0, [0.0])
    a, b = flow
    gwf_sim = flopy.mf6.MFSimulation(sim_name="gwf", exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(gwf_sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(gwf_sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [(0, ic), 10.0 - 0.1 * (a * xc + b * yc)] for ic, xc, yc, *_ in kw["cell2d"]
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="gwf.bud",
        head_filerecord="gwf.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(gwf_sim)
    gwf_sim.write_simulation(silent=True)
    assert gwf_sim.run_simulation(silent=True)[0]

    prt_ws = ws / "prt"
    prt_sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=prt_ws)
    prt_sim.simulation_data.float_precision = 17
    prt_sim.simulation_data.float_characters = 26
    flopy.mf6.ModflowTdis(prt_sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    prt = flopy.mf6.ModflowPrt(prt_sim, modelname="prt")
    flopy.mf6.ModflowPrtdisv(prt, **kw)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename="prt.prp",
        nreleasepts=len(pts),
        packagedata=[[k, (0, ic), x, y, 0.5] for k, (ic, x, y) in enumerate(pts)],
        perioddata={0: [("FIRST",)]},
        dev_forceternary=True,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=["prt.trk.csv"])
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", ws.absolute() / "gwf.hds"),
            ("GWFBUDGET", ws.absolute() / "gwf.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(prt_sim, pname="ems", filename="prt.ems")
    prt_sim.register_solution_package(ems, [prt.name])
    prt_sim.write_simulation(silent=True)
    assert prt_sim.run_simulation(silent=True)[0]

    trk = pd.read_csv(prt_ws / "prt.trk.csv")
    assert trk.irpt.nunique() == len(pts)
    return trk


def cells_visited(trk, irpt):
    seq = []
    for c in trk[trk.irpt == irpt].icell:
        if not seq or c != seq[-1]:
            seq.append(c)
    return seq


@pytest.mark.developmode
def test_spoke(function_tmpdir, targets):
    d = 0.7
    pts, expected = [], []
    for i in range(1, N - 2):
        for j in range(1, N - 2):
            xc, yc = (j + 0.5) * d, (N - i - 0.5) * d
            for f in (0.25, 0.5, 0.75):
                pts.append((i * N + j, xc + f * d / 2, yc - f * d / 2))
                # right neighbor, then the diagonal cell, to the grid's edge
                chain = [i * N + j + 1]
                for k in range(1, N - max(i, j)):
                    chain += [chain[-1] + 1, chain[-1] + 1 + N]
                expected.append(chain)
    trk = run_sims(function_tmpdir, targets["mf6"], d, (1.0, -1.0), pts)
    wrong = [
        k + 1
        for k, chain in enumerate(expected)
        if cells_visited(trk, k + 1)[: len(chain)] != chain
    ]
    assert not wrong, (
        f"particles {wrong} left the chain of right neighbors and diagonal cells"
    )


# flow toward a vertex, and the neighbor the particle passes through there
CENTER_CASES = {
    "lower-right": ((1.0, -1.0), 1),
    "upper-right": ((1.0, 1.0), -N),
    "lower-left": ((-1.0, -1.0), N),
    "upper-left": ((-1.0, 1.0), -1),
}


@pytest.mark.developmode
@pytest.mark.parametrize("case", list(CENTER_CASES))
def test_center(function_tmpdir, targets, case):
    flow, step = CENTER_CASES[case]
    pts = [
        (i * N + j, j + 0.5, N - i - 0.5)
        for i in range(2, N - 2)
        for j in range(2, N - 2)
    ]
    trk = run_sims(function_tmpdir, targets["mf6"], 1.0, flow, pts)
    wrong = [
        k + 1
        for k, (ic, x, y) in enumerate(pts)
        if cells_visited(trk, k + 1)[1:2] != [ic + 1 + step]
    ]
    assert not wrong, f"particles {wrong} didn't pass through cell offset {step}"
