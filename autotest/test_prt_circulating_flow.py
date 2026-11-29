"""
A particle caught circling a vertex.

Flow circulates clockwise around the center vertex of a 2x2 grid:
cell 1 -> 2 -> 4 -> 3 -> 1, the same rate across each internal face.
A head-driven flow field can't do this, so the GWF model's face flows
are overwritten in its budget file before PRT reads them. A particle
released at the center vertex goes round it without reaching the end
of the time step: with Pollock's method it exits each cell in zero
time, with the ternary method in a tiny but nonzero time. It is stopped
when it first exits a cell through a face it already exited in the
time step.

Cases run Pollock's method on a DIS grid and a DISV grid, and the
ternary method on the DISV grid.
"""

import subprocess
from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.mf6.utils import MfGrdFile
from flopy.utils.gridutil import get_disv_kwargs

CASES = [("dis", "pollock"), ("disv", "pollock"), ("disv", "ternary")]
nrow = ncol = 2
top, botm = 1.0, 0.0
q = 1.0
# clockwise around the center vertex, as (from, to) cell numbers;
# cells are numbered row by row from the top left
CIRCULATION = [(1, 2), (2, 4), (4, 3), (3, 1)]
CENTER = (1.0, 1.0)
TIMEOUT = 60  # seconds

RELEASE, EXIT, TERMINATE = 0, 1, 3
TERM_NO_EXITS_SUB = 9


def tdis(sim):
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])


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
                botm=[botm],
            ),
        )


def run_gwf(ws, mf6, grid):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", exe_name=mf6, sim_ws=ws)
    tdis(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_dis(gwf, grid)
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=0, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="gwf.bud",
        head_filerecord="gwf.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim)
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


def circulate(ws, grid):
    """Overwrite the face flows in the budget file with the circulation."""
    grb = MfGrdFile(Path(ws) / f"gwf.{grid}.grb", verbose=False)
    ia, ja = grb.ia, grb.ja  # 0-based
    flowja = np.zeros(len(ja), dtype="<f8")
    for n in range(len(ia) - 1):
        for ipos in range(ia[n] + 1, ia[n + 1]):
            m = ja[ipos]
            # positive is flow into cell n
            if (m + 1, n + 1) in CIRCULATION:
                flowja[ipos] = q
            elif (n + 1, m + 1) in CIRCULATION:
                flowja[ipos] = -q
    assert np.count_nonzero(flowja) == 2 * len(CIRCULATION)

    # one record, written by MF6 as: kstp, kper (int32), text (16 chars),
    # ndim1-3 (int32), imeth (int32), delt, pertim, totim (float64), data
    bud = Path(ws) / "gwf.bud"
    b = bytearray(bud.read_bytes())
    o = b.index(b"    FLOW-JA-FACE")
    assert b.count(b"    FLOW-JA-FACE") == 1
    ndim = tuple(np.frombuffer(b, "<i4", 3, o + 16))
    imeth = np.frombuffer(b, "<i4", 1, o + 28)[0]
    assert ndim == (len(ja), 1, -1) and imeth == 1, (ndim, imeth)
    start = o + 16 + 12 + 4 + 24
    b[start : start + flowja.nbytes] = flowja.tobytes()
    bud.write_bytes(bytes(b))


def write_prt(ws, gwf_ws, mf6, grid, method):
    sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=ws)
    tdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    add_dis(prt, grid)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    x, y = CENTER
    cellid = (0, 0, 0) if grid == "dis" else (0, 0)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename="prt.prp",
        nreleasepts=1,
        packagedata=[[0, cellid, x, y, 0.5]],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dev_forceternary=method == "ternary",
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


@pytest.mark.parametrize("grid,method", CASES)
def test_circulating_flow(grid, method, function_tmpdir, targets):
    mf6 = targets["mf6"]
    gwf_ws = function_tmpdir / "gwf"
    prt_ws = function_tmpdir / "prt"
    run_gwf(gwf_ws, mf6, grid)
    circulate(gwf_ws, grid)
    write_prt(prt_ws, gwf_ws, mf6, grid, method)

    try:
        proc = subprocess.run(
            [mf6], cwd=prt_ws, capture_output=True, text=True, timeout=TIMEOUT
        )
    except subprocess.TimeoutExpired:
        pytest.fail(f"PRT didn't finish in {TIMEOUT} s: particle stuck circling")
    assert proc.returncode == 0, proc.stdout

    trk = pd.read_csv(prt_ws / "prt.trk.csv")
    assert trk.ireason.iloc[0] == RELEASE
    # it stays at the vertex
    if method == "pollock":
        assert (trk.t == 0).all(), trk
    else:
        assert (trk.t < 1e-9).all(), trk
    assert np.allclose(trk[["x", "y"]], CENTER, rtol=0, atol=1e-9), trk

    # it goes round the vertex, exiting each cell in turn
    exits = trk[trk.ireason == EXIT]
    order = [a for a, _ in CIRCULATION]
    start = order.index(exits.icell.iloc[0])
    expected = [order[(start + i) % len(order)] for i in range(len(exits))]
    assert list(exits.icell) == expected

    # and is stopped on its first return, with a status and a warning.
    # Pollock's method stops it at the subcell exit, before the repeat
    # cell exit, the ternary method at the repeat cell exit.
    last = trk.iloc[-1]
    assert last.ireason == TERMINATE and last.istatus == TERM_NO_EXITS_SUB, trk
    assert len(exits) == len(CIRCULATION) + (method == "ternary"), trk
    lst = (prt_ws / "mfsim.lst").read_text()
    assert "status 9" in lst
