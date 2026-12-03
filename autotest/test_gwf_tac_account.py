"""
Tests the TAC water account: the DATA-TAC record and its balance with storage.

A row of five cells, 100 m on each side, from 0 m to 10 m, has constant heads
of 8 m and 4 m at its ends. There are four stress periods of one 1-day time
step. Cells 2 and 3 are made inactive in period 2; cell 2 is reactivated with
HEAD 9 m in period 3 and cell 3 with HEADPREVIOUS in period 4.

Cases:
  - tac-acct    : convertible cells with a specific yield of 0.1; the water held
                  in a cell is the specific yield times its area times its head
                  above the bottom.
  - tac-acct-ss : confined cells with a specific storage of 1e-4; the water held
                  is measured from the cell middle (5 m), as STO measures it.

Checks:
  - DATA-TAC is in the budget file in every step, with no entries in period 1,
    and gives the water removed at deactivation (at the head of the previous
    step) and added at reactivation (at the reactivation head).
  - The water held in the active cells changes, in every step, by the water
    released from storage (STO-SY or STO-SS) plus the water TAC added minus the
    water it removed.
  - The CELLSTATUS file has the status at the start and after each change.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["tac-acct", "tac-acct-ss"]
nper = 4
ncol = 5
area = 100.0 * 100.0
thick = 10.0
sy = 0.1
ss = 1.0e-4
hreact = 9.0
chd_cols = (0, ncol - 1)


def build_models(idx, test):
    name = cases[idx]
    conv = name == "tac-acct"
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, inner_dvclose=1e-10, outer_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=thick, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=int(conv), k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(
        gwf,
        save_flows=True,
        iconvert=int(conv),
        ss=0.0 if conv else ss,
        sy=sy if conv else 0.0,
        transient={0: True},
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, ncol - 1), 4.0]]
    )
    flopy.mf6.ModflowGwftac(
        gwf,
        cellstatus_filerecord=f"{name}.cellstatus",
        perioddata={
            1: [[(0, 0, 1), "INACTIVE"], [(0, 0, 2), "INACTIVE"]],
            2: [[(0, 0, 1), "HEAD", hreact]],
            3: [[(0, 0, 2), "HEADPREVIOUS"]],
        },
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim, None


def held_in_cell(name, h):
    """Water held in a cell at head h, as the storage terms measure it."""
    if name == "tac-acct":
        return sy * area * h
    return ss * area * thick * (h - thick / 2.0)


def check_output(idx, test):
    name = cases[idx]
    stotext = "STO-SY" if name == "tac-acct" else "STO-SS"
    heads = flopy.utils.HeadFile(test.workspace / f"{name}.hds").get_alldata()
    h = heads[:, 0, 0, :]
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")

    added = np.zeros(nper)
    removed = np.zeros(nper)
    for kper in range(nper):
        tac = cbc.get_data(text="DATA-TAC", kstpkper=(0, kper))[0]
        added[kper] = tac["VOLADDED"].sum()
        removed[kper] = tac["VOLREMOVED"].sum()
        nodes = sorted(tac["node"])
        expected_nodes = [[], [2, 3], [2], [3]][kper]
        assert nodes == expected_nodes, (kper, nodes)

    # water removed at the end-of-period-1 heads, added at the reactivation heads
    vol_removed = held_in_cell(name, h[0, 1]) + held_in_cell(name, h[0, 2])
    assert np.isclose(removed[1], vol_removed, rtol=1e-10)
    assert np.isclose(added[2], held_in_cell(name, hreact), rtol=1e-10)
    assert np.isclose(added[3], held_in_cell(name, h[0, 2]), rtol=1e-10)

    # water held in active cells, other than constant-head cells
    def held(kper):
        total = 0.0
        for j in range(ncol):
            if j in chd_cols or abs(h[kper, j]) > 1e29:
                continue
            total += held_in_cell(name, h[kper, j])
        return total

    status = flopy.utils.HeadFile(
        test.workspace / f"{name}.cellstatus", text="CELLSTATUS"
    ).get_alldata()[:, 0, 0, :]
    expected = [[1, 1, 1, 1, 1], [1, 0, 0, 1, 1], [1, 1, 0, 1, 1], [1, 1, 1, 1, 1]]
    assert np.array_equal(status, expected), status

    for kper in range(1, nper):
        sto = cbc.get_data(text=stotext, kstpkper=(0, kper))[0]
        release = sto.sum()
        change = held(kper) - held(kper - 1)
        assert np.isclose(
            change, -release + added[kper] - removed[kper], rtol=1e-8, atol=1e-6
        ), (kper, change, release, added[kper], removed[kper])


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
