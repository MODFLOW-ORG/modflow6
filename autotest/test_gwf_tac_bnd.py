"""
Tests boundary packages on cells the TAC Package deactivates and reactivates.

Confined cells 100 m on each side, 10 m thick, with specific storage; three
stress periods of one 1-day time step. The TAC cell is made inactive in period
2 and reactivated with HEAD 6 m in period 3.

Cases:
  - tac-rch     : two layers of three cells; recharge on the top layer moves to
                  the cell below the TAC cell in period 2 and back in period 3.
  - tac-maw     : one row of five cells, constant heads of 6 m at both ends,
                  and a well pumping 100 m3/d connected to cells 2 and 4; the
                  connection to cell 2 (the TAC cell) carries no flow in period
                  2, so cell 4 supplies the whole rate.
  - tac-maw-err : as tac-maw, with the well connected only to cell 2 (xfail).
  - tac-lak     : as tac-maw, with a lake connected horizontally to cells 2 and
                  4 instead of the well and fed by an inflow of 50 m3/d; both
                  connections carry flow, except the connection to cell 2 in
                  period 2, whose wetted area is also zero then.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["tac-rch", "tac-maw", "tac-maw-err", "tac-lak"]
nper = 3
delr = 100.0
rate = -100.0


def build_models(idx, test):
    name = cases[idx]
    rch = name == "tac-rch"
    nlay, ncol = (2, 3) if rch else (1, 5)
    tac_cell = (0, 0, 1)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=1,
        ncol=ncol,
        delr=delr,
        delc=delr,
        top=20.0 if rch else 10.0,
        botm=[10.0, 0.0] if rch else 0.0,
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-4, sy=0.0, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[[(nlay - 1, 0, 0), 6.0], [(nlay - 1, 0, ncol - 1), 6.0]],
    )
    if rch:
        flopy.mf6.ModflowGwfrch(
            gwf,
            save_flows=True,
            stress_period_data=[[(0, 0, j), 0.001] for j in range(ncol)],
        )
    elif name == "tac-lak":
        lak = flopy.mf6.ModflowGwflak(
            gwf,
            save_flows=True,
            packagedata=[[0, 6.0, 2]],
            connectiondata=[
                [0, i, c, "HORIZONTAL", 0.1, 0.0, 10.0, delr, delr]
                for i, c in enumerate([(0, 0, 1), (0, 0, 3)])
            ],
            perioddata={0: [[0, "INFLOW", -rate / 2.0]]},
        )
        lak.obs.initialize(
            filename=f"{name}.lak.obs",
            continuous={
                (f"{name}.lak.obs.bsv", "binary"): [("wa1", "wetted-area", 1, 1)]
            },
        )
    else:
        conns = [(0, 0, 1)] if name == "tac-maw-err" else [(0, 0, 1), (0, 0, 3)]
        flopy.mf6.ModflowGwfmaw(
            gwf,
            save_flows=True,
            no_well_storage=True,
            packagedata=[[0, 0.1, 0.0, 6.0, "THIEM", len(conns)]],
            connectiondata=[
                [0, i, c, 10.0, 0.0, 1.0, 0.1] for i, c in enumerate(conns)
            ],
            perioddata={0: [[0, "RATE", rate]]},
        )
    flopy.mf6.ModflowGwftac(
        gwf,
        perioddata={1: [[tac_cell, "INACTIVE"]], 2: [[tac_cell, "HEAD", 6.0]]},
    )
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord=f"{name}.cbc", saverecord=[("BUDGET", "ALL")]
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    if name == "tac-maw-err":
        listing = (test.workspace / "mfsim.lst").read_text()
        assert "Every connection of maw well 1" in listing
        return
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    if name == "tac-rch":
        # node numbers of the recharge cells in each period; the middle cell
        # of the top layer is node 2 and the cell below it is node 5
        for kper, below in enumerate([False, True, False]):
            rch = cbc.get_data(text="RCH", kstpkper=(0, kper))[0]
            nodes = sorted(rch["node"])
            assert nodes == ([1, 3, 5] if below else [1, 2, 3]), (kper, nodes)
        return
    if name == "tac-lak":
        obs = flopy.utils.Mf6Obs(
            test.workspace / f"{name}.lak.obs.bsv", isBinary=True
        ).get_data()
        wa = obs["WA1"]
        assert wa[0] > 0.0 and wa[1] == 0.0 and wa[2] > 0.0, wa
        for kper in range(nper):
            lak = cbc.get_data(text="LAK", kstpkper=(0, kper))[0]
            q = {int(nd): qq for nd, qq in zip(lak["node"], lak["q"])}
            assert q[4] != 0.0, (kper, q)
            if kper == 1:
                assert q.get(2, 0.0) == 0.0, q
            else:
                assert q[2] != 0.0, q
        return
    for kper in range(nper):
        maw = cbc.get_data(text="MAW", kstpkper=(0, kper))[0]
        q = {int(nd): qq for nd, qq in zip(maw["node"], maw["q"])}
        assert np.isclose(abs(sum(q.values())), abs(rate), rtol=1e-8), (kper, q)
        if kper == 1:
            assert q.get(2, 0.0) == 0.0, q
        else:
            assert q[2] != 0.0 and q[4] != 0.0, q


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
