"""
Regression test of a small pit excavated and partly backfilled with TAC.

A cross section of seven columns and three layers, 100 m wide, from 0 m to
30 m, with layers 10 m thick, convertible cells with a specific yield of 0.1,
constant heads of 28 m in the end columns, and recharge on the highest active
cell. Four stress periods of one 10-day time step:

  1. no pit;
  2. the first bench (layer 1, columns 3 to 5) is excavated; drains on the walls
     and floor of the pit act as seepage faces at the pit floor (20 m);
  3. the second bench (layer 2, columns 3 to 5) is excavated; the drains follow
     the walls and floor down to 10 m;
  4. the second bench is backfilled with HEADNEIGHBOR, the drains are removed,
     and a lake, inactive until then, is made active in the open first bench,
     connected to the backfill below and the walls beside it.

Checks: the model budget closes in every step; the drains discharge in
periods 2 and 3 and are gone in period 4; recharge moves to the pit floor and
onto the backfill; the water TAC removes when the first bench is excavated is
the specific yield water of those cells; and the lake stage rises above the
pit floor once the lake is active.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["tac-pit"]
nper = 4
nlay, ncol = 3, 7
delr = 100.0
area = delr * delr
top = 30.0
botm = [20.0, 10.0, 0.0]
sy = 0.1
pit = [2, 3, 4]


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(10.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-9,
        outer_dvclose=1e-9,
        outer_maximum=100,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=28.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=sy, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[[(k, 0, j), 28.0] for k in range(nlay) for j in (0, 6)],
    )
    flopy.mf6.ModflowGwfrch(
        gwf,
        save_flows=True,
        stress_period_data=[[(0, 0, j), 1e-3] for j in range(ncol)],
    )

    # seepage faces on the pit walls and floor while it is excavated
    cond = 100.0
    drn1 = [[(0, 0, 1), 20.0, cond], [(0, 0, 5), 20.0, cond]]
    drn1 += [[(1, 0, j), 20.0, cond] for j in pit]
    drn2 = [[(0, 0, 1), 20.0, cond], [(0, 0, 5), 20.0, cond]]
    drn2 += [[(1, 0, 1), 10.0, cond], [(1, 0, 5), 10.0, cond]]
    drn2 += [[(2, 0, j), 10.0, cond] for j in pit]
    flopy.mf6.ModflowGwfdrn(
        gwf, save_flows=True, stress_period_data={1: drn1, 2: drn2, 3: []}
    )

    # the lake in the open first bench, on the backfill and against the walls
    conn = [
        [0, i, (1, 0, j), "VERTICAL", 1.0, 0.0, 0.0, 0.0, 0.0]
        for i, j in enumerate(pit)
    ]
    conn += [
        [0, len(pit) + i, (0, 0, j), "HORIZONTAL", 1.0, 20.0, 30.0, 50.0, delr]
        for i, j in enumerate((1, 5))
    ]
    # the implicit lake solution converges as the lake fills from its floor
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        save_flows=True,
        implicit=True,
        packagedata=[[0, 20.0, len(conn)]],
        connectiondata=conn,
        perioddata={0: [[0, "STATUS", "INACTIVE"]], 3: [[0, "STATUS", "ACTIVE"]]},
    )
    lak.obs.initialize(
        filename=f"{name}.lak.obs",
        continuous={(f"{name}.lak.obs.bsv", "binary"): [("stage", "stage", 1)]},
    )

    flopy.mf6.ModflowGwftac(
        gwf,
        perioddata={
            1: [[(0, 0, j), "INACTIVE"] for j in pit],
            2: [[(1, 0, j), "INACTIVE"] for j in pit],
            3: [[(1, 0, j), "HEADNEIGHBOR"] for j in pit],
        },
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord={0: [("HEAD", "ALL"), ("BUDGET", "ALL")], 1: [("BUDGET", "ALL")]},
        printrecord=[("BUDGET", "ALL")],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]

    # the model budget closes in every step
    lines = (test.workspace / f"{name}.lst").read_text().splitlines()
    discrepancy = []
    in_model_budget = False
    for line in lines:
        if "VOLUME BUDGET FOR ENTIRE MODEL" in line:
            in_model_budget = True
        elif in_model_budget and "PERCENT DISCREPANCY" in line:
            discrepancy.append(float(line.split()[-1]))
            in_model_budget = False
    assert len(discrepancy) == nper, discrepancy
    assert np.all(np.abs(discrepancy) < 0.01), discrepancy

    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    heads = flopy.utils.HeadFile(test.workspace / f"{name}.hds").get_data()

    def node(k, j):
        return k * ncol + j + 1

    # seepage faces discharge while the pit is excavated, and are removed after
    walls = {node(0, 1), node(0, 5)}
    floors = [
        {node(1, j) for j in pit},
        {node(1, 1), node(1, 5)} | {node(2, j) for j in pit},
    ]
    for kper in (1, 2):
        drn = cbc.get_data(text="DRN", kstpkper=(0, kper))[0]
        q = {int(n): qq for n, qq in zip(drn["node"], drn["q"])}
        assert set(q) == walls | floors[kper - 1], (kper, sorted(q))
        assert all(qq <= 0.0 for qq in q.values()), (kper, q)
        assert all(q[n] < 0.0 for n in floors[kper - 1]), (kper, q)
    drn = cbc.get_data(text="DRN", kstpkper=(0, 3))[0]
    assert drn["q"].size == 0, drn

    # recharge on the pit columns moves to the pit floor and onto the backfill
    pit_layer = [0, 1, 2, 1]
    for kper in range(nper):
        rch = cbc.get_data(text="RCH", kstpkper=(0, kper))[0]
        nodes = set(int(n) for n in rch["node"])
        expected = {node(pit_layer[kper] if j in pit else 0, j) for j in range(ncol)}
        assert nodes == expected, (kper, sorted(nodes))

    # water removed with the first bench: specific yield water above its bottom
    tac = cbc.get_data(text="DATA-TAC", kstpkper=(0, 1))[0]
    assert sorted(int(n) for n in tac["node"]) == [node(0, j) for j in pit]
    expected = sum(sy * area * (min(heads[0, 0, j], top) - botm[0]) for j in pit)
    # Newton smooths the saturation near the cell top and bottom
    assert np.isclose(tac["VOLREMOVED"].sum(), expected, rtol=1e-5)

    # the lake exchanges water with the aquifer and fills above the pit floor
    stage = flopy.utils.Mf6Obs(
        test.workspace / f"{name}.lak.obs.bsv", isBinary=True
    ).get_data()["STAGE"]
    assert len(stage) == nper, stage
    assert stage[3] > botm[0], stage
    lak = cbc.get_data(text="LAK", kstpkper=(0, 3))[0]
    assert np.any(lak["q"] != 0.0), lak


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
