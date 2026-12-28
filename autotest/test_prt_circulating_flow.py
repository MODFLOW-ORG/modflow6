"""
Particles circling a vertex.

Flow circulates clockwise around the center vertex of a 2x2 grid:
cell 1 -> 2 -> 4 -> 3 -> 1, the same rate across each internal face.
A head-driven flow field can't do this, so the GWF model's face flows
are overwritten in its budget file before PRT reads them.

Cases run Pollock's method on a DIS grid and a DISV grid, and the
ternary method on the DISV grid.
"""

import re
from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.mf6.utils import MfGrdFile
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework

CASES = [
    ("dis", "pollock"),
    ("disv", "pollock"),
    pytest.param("disv", "ternary", marks=pytest.mark.developmode),
]
nrow = ncol = 2
top, botm = 1.0, 0.0
q = 1.0
# clockwise around the center vertex, as (from, to) cell numbers;
# cells are numbered row by row from the top left
CIRCULATION = [(1, 2), (2, 4), (4, 3), (3, 1)]
CENTER = (1.0, 1.0)
# a lap of the orbit through the cell centers, 4 cells at ln(4) / v
LAP = 4 * np.log(4) / 10.0

RELEASE, EXIT, TERMINATE = 0, 1, 3
TERM_NO_EXITS_SUB, TERM_TIMEOUT = 9, 10


def tdis(sim, perlen=1.0, backward=False):
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)], backward=backward)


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


def build_prt(ws, gwf_ws, mf6, grid, method, xy, perlen, backward=False):
    sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=ws)
    tdis(sim, perlen, backward=backward)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    add_dis(prt, grid)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    x, y = xy
    cellid = (0, 0, 0) if grid == "dis" else (0, 0)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename="prt.prp",
        nreleasepts=1,
        packagedata=[[0, cellid, x, y, 0.5]],
        nreleasetimes=1,
        releasetimes=[(perlen if backward else 0.0,)],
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
    return sim


def build_models(test, grid, method, xy=CENTER, perlen=1.0, backward=False):
    """Run GWF and overwrite its face flows, then build PRT."""
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    run_gwf(gwf_ws, mf6, grid)
    circulate(gwf_ws, grid)
    return build_prt(
        test.workspace / "prt",
        gwf_ws,
        mf6,
        grid,
        method,
        xy,
        perlen,
        backward=backward,
    )


def load_output(test):
    prt_ws = test.workspace / "prt"
    trk = pd.read_csv(prt_ws / "prt.trk.csv")
    lst = (prt_ws / "mfsim.lst").read_text()
    return trk, lst


def check_flow(test, method):
    trk, lst = load_output(test)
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

    # and is stopped on its second lap, with a status and a warning.
    last = trk.iloc[-1]
    assert last.ireason == TERMINATE and last.istatus == TERM_NO_EXITS_SUB, trk
    assert len(CIRCULATION) <= len(exits) <= len(CIRCULATION) + 1, trk
    assert "closed loop" in lst


def check_orbit(test, perlen):
    trk, lst = load_output(test)
    exits = trk[trk.ireason == EXIT]
    last = trk.iloc[-1]
    assert last.ireason == TERMINATE, trk
    if perlen / LAP > 1000:
        # on its second lap
        assert last.istatus == TERM_NO_EXITS_SUB, trk
        assert len(CIRCULATION) <= len(exits) <= len(CIRCULATION) + 1, trk
        assert "closed loop" in lst
    else:
        # it orbits until the end of the time step
        assert last.istatus == TERM_TIMEOUT and last.t == perlen, trk
        assert len(exits) > perlen / LAP * len(CIRCULATION) - 1, trk
        assert "closed loop" not in lst


@pytest.mark.parametrize("grid,method", CASES)
def test_circulating_flow(grid, method, function_tmpdir, targets):
    test = TestFramework(
        name=f"{grid}-{method}",
        workspace=function_tmpdir,
        build=lambda t: build_models(t, grid, method),
        check=lambda t: check_flow(t, method),
        targets=targets,
        compare=None,
    )
    test.run()


@pytest.mark.parametrize("perlen", [10.0, 1e4])
@pytest.mark.parametrize("grid,method", CASES)
def test_circulating_orbit(grid, method, perlen, function_tmpdir, targets):
    test = TestFramework(
        name=f"{grid}-{method}",
        workspace=function_tmpdir,
        build=lambda t: build_models(t, grid, method, xy=(0.5, 1.5), perlen=perlen),
        check=lambda t: check_orbit(t, perlen),
        targets=targets,
        compare=None,
    )
    test.run()


def check_orbit_backward(test, perlen):
    trk, lst = load_output(test)
    last = trk.iloc[-1]
    assert last.ireason == TERMINATE and last.istatus == TERM_NO_EXITS_SUB, trk
    assert last.t > perlen - 2 * LAP
    flat = " ".join(lst.split())
    m = re.search(r"Terminated with status 9 at time ([0-9.eE+-]+)\.", flat)
    assert m is not None, flat
    assert np.isclose(float(m.group(1)), last.t, rtol=1e-5)


def test_circulating_orbit_backward(function_tmpdir, targets):
    perlen = 1e3
    test = TestFramework(
        name="dis-pollock-backward",
        workspace=function_tmpdir,
        build=lambda t: build_models(
            t, "dis", "pollock", xy=(0.5, 1.5), perlen=perlen, backward=True
        ),
        check=lambda t: check_orbit_backward(t, perlen),
        targets=targets,
        compare=None,
    )
    test.run()
