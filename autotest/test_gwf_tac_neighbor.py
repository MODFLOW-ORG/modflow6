"""
Tests TAC reactivation from neighbor heads (HEADNEIGHBOR, HEADNBR_WEIGHTED).

A row of five confined cells, 100 m on each side and 10 m thick, has constant
heads of 8 m and 4 m at its ends and specific storage. Cells 2 to 4 are made
inactive in period 2 and reactivated together in period 3; each period is one
1-day time step. The head a cell starts period 3 from is recovered from its
storage term.

Cases:
  - tac-nbr     : HEADNEIGHBOR fills ring by ring: 8 m and 4 m beside the
                  constant heads, then 6 m in the middle.
  - tac-nbrw    : HEADNBR_WEIGHTED with K of 4 m/d in cell 4; the middle cell
                  takes the conductance-weighted mean, (10 x 8 + 16 x 4) / 26.
  - tac-nbrw-tvk : as tac-nbrw, with the K of cell 4 set by TVK in period 3;
                  the weights use the new K.
  - tac-nbr-dry : convertible cells; cell 4 is dry (its bottom is above the
                  heads), and cell 3 is reactivated alone with HEADNEIGHBOR, so
                  its only neighbors are a TAC cell and a dry cell: it starts
                  dry (head HDRY).
  - tac-nbr-dry-nwt : as tac-nbr-dry, with Newton-Raphson, where cell 3 starts
                  active with its head at its bottom (0 m) instead.
  - tac-nbr-conf-err : as tac-nbr-dry, with cell 3 confined, which cannot start
                  dry (xfail).
  - tac-nbr-err : only the middle cell is reactivated, and its neighbors stay
                  inactive (xfail).
  - tac-nbr-seed : the middle cell is reactivated with HEAD 10 m and the others
                  with HEADNEIGHBOR; in the first ring they take the mean of the
                  constant head and the seed, 9 m and 7 m.
  - tac-nbr-mixed : as tac-nbrw, with the outer cells reactivated by
                  HEADNEIGHBOR and the middle cell by HEADNBR_WEIGHTED.
  - tac-nbr-disv : two layers of three DISV cells; the middle top cell is
                  reactivated with HEADNEIGHBOR from constant heads of 8 m and
                  4 m beside it and 9 m below it, so its start is 7 m.
  - tac-prev-dry : as tac-nbr-dry, with the dry cell 4 made inactive and
                  reactivated with HEADPREVIOUS; it starts dry again.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "tac-nbr",
    "tac-nbrw",
    "tac-nbrw-tvk",
    "tac-nbr-dry",
    "tac-nbr-dry-nwt",
    "tac-nbr-conf-err",
    "tac-nbr-err",
    "tac-nbr-seed",
    "tac-nbr-mixed",
    "tac-nbr-disv",
    "tac-prev-dry",
]
nper = 3
ncol = 5
delr = 100.0
thick = 10.0
ss = 1.0e-4
hdry = -1.0e30
block = [(0, 0, 1), (0, 0, 2), (0, 0, 3)]
expected_start = {
    "tac-nbr": [8.0, 6.0, 4.0],
    "tac-nbrw": [8.0, (10.0 * 8.0 + 16.0 * 4.0) / 26.0, 4.0],
    "tac-nbrw-tvk": [8.0, (10.0 * 8.0 + 16.0 * 4.0) / 26.0, 4.0],
    "tac-nbr-seed": [9.0, 10.0, 7.0],
    "tac-nbr-mixed": [8.0, (10.0 * 8.0 + 16.0 * 4.0) / 26.0, 4.0],
    "tac-nbr-disv": [(8.0 + 4.0 + 9.0) / 3.0],
}
disv_cell = (0, 1)


def build_disv(idx, test):
    """Two layers of three DISV cells; only the middle top cell is TAC."""
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(
        sim, inner_dvclose=1e-10, outer_dvclose=1e-10, linear_acceleration="CG"
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    vertices = [[i, delr * i, delr] for i in range(4)]
    vertices += [[4 + i, delr * i, 0.0] for i in range(4)]
    cell2d = [
        [j, delr * (j + 0.5), delr / 2, 4, j, j + 1, j + 5, j + 4] for j in range(3)
    ]
    flopy.mf6.ModflowGwfdisv(
        gwf,
        nlay=2,
        ncpl=3,
        nvert=len(vertices),
        vertices=vertices,
        cell2d=cell2d,
        top=2 * thick,
        botm=[thick, 0.0],
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(
        gwf, save_flows=True, iconvert=0, ss=ss, sy=0.0, transient={0: True}
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0), 8.0], [(0, 2), 4.0], [(1, 1), 9.0]]
    )
    flopy.mf6.ModflowGwftac(
        gwf,
        perioddata={1: [[disv_cell, "INACTIVE"]], 2: [[disv_cell, "HEADNEIGHBOR"]]},
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")],
    )
    return sim, None


def build_models(idx, test):
    name = cases[idx]
    if name == "tac-nbr-disv":
        return build_disv(idx, test)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    accel = "BICGSTAB" if name == "tac-nbr-dry-nwt" else "CG"
    flopy.mf6.ModflowIms(
        sim, inner_dvclose=1e-10, outer_dvclose=1e-10, linear_acceleration=accel
    )
    newton = "NEWTON" if name == "tac-nbr-dry-nwt" else None
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions=newton)
    dry = name in ("tac-nbr-dry", "tac-nbr-dry-nwt", "tac-nbr-conf-err", "tac-prev-dry")
    botm = [0.0, 0.0, 0.0, 9.5, 0.0] if dry else 0.0
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=delr, delc=delr, top=thick, botm=botm
    )
    k = [1.0, 1.0, 1.0, 4.0, 1.0] if name in ("tac-nbrw", "tac-nbr-mixed") else 1.0
    icelltype = int(dry)
    if name == "tac-nbr-conf-err":
        icelltype = [1, 1, 0, 1, 1]
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=k)
    if name == "tac-nbrw-tvk":
        npf.tvk.initialize(perioddata={2: [[(0, 0, 3), "K", 4.0]]})
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(
        gwf, save_flows=True, iconvert=0, ss=ss, sy=0.0, transient={0: True}
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, ncol - 1), 4.0]]
    )
    weighted = name in ("tac-nbrw", "tac-nbrw-tvk")
    option = "HEADNBR_WEIGHTED" if weighted else "HEADNEIGHBOR"
    deact = block[:2] if dry else block
    react = [block[1]] if name == "tac-nbr-err" or dry else block
    spd = {
        1: [[cell, "INACTIVE"] for cell in deact],
        2: [[cell, option] for cell in react],
    }
    if name == "tac-nbr-seed":
        spd[2] = [
            [block[0], "HEADNEIGHBOR"],
            [block[1], "HEAD", 10.0],
            [block[2], "HEADNEIGHBOR"],
        ]
    elif name == "tac-nbr-mixed":
        spd[2] = [
            [block[0], "HEADNEIGHBOR"],
            [block[1], "HEADNBR_WEIGHTED"],
            [block[2], "HEADNEIGHBOR"],
        ]
    elif name == "tac-prev-dry":
        spd = {1: [[block[2], "INACTIVE"]], 2: [[block[2], "HEADPREVIOUS"]]}
    flopy.mf6.ModflowGwftac(gwf, perioddata=spd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    if name.endswith("-err"):
        listing = (test.workspace / "mfsim.lst").read_text()
        assert "is reactivated from its neighbors" in listing
        return
    hend = flopy.utils.HeadFile(test.workspace / f"{name}.hds").get_data(
        kstpkper=(0, 2)
    )
    if name == "tac-nbr-dry":
        assert hend[block[1]] == hdry
        return
    if name == "tac-prev-dry":
        assert hend[block[2]] == hdry, hend
        return
    if name == "tac-nbr-dry-nwt":
        assert abs(hend[block[1]]) < 1e-6, hend
        return
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    sto = cbc.get_data(text="STO-SS", kstpkper=(0, 2))[0]
    coef = ss * delr * delr * thick
    # flopy reads DISV output with a row axis
    cells = [(0, 0, disv_cell[1])] if name == "tac-nbr-disv" else block
    for cell, hexp in zip(cells, expected_start[name]):
        hstart = hend[cell] + sto[cell] / coef
        assert np.isclose(hstart, hexp, rtol=1e-10), (cell, hstart, hexp)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=name.endswith("-err"),
    )
    test.run()
