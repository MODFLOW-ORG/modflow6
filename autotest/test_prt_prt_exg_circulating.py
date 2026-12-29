"""
Particles circling a vertex shared by two PRT models.

Each model has one column of two unit cells. The models are side by side,
so the four cells meet at a vertex on the interface. Flow circulates
clockwise around it: up in the left model, across to the right model in
the top row, down in the right model, and back in the bottom row.
A head-driven flow field can't do this, so the GWF models' face flows are
overwritten in their budget files before PRT reads them.

Cases:
  vertex: released at the vertex, the particle goes round without moving
  orbitend: released at a cell center, it orbits until the end of the
    time step
  orbitstop: as above, but in a time step long enough for more than 1000
    laps, so it is stopped on its second lap
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

simname = "prtexgcirc"
cases = ["vertex", "orbitend", "orbitstop"]
release = {"vertex": (1.0, 1.0), "orbitend": (0.5, 1.5), "orbitstop": (0.5, 1.5)}
perlen = {"vertex": 1.0, "orbitend": 10.0, "orbitstop": 1e4}
sides = ["l", "r"]
q = 1.0
# a lap of the orbit through the cell centers, 4 cells at ln(4) / v
LAP = 4 * np.log(4) / 10.0

EXIT, TERMINATE = 1, 3
TERM_NO_EXITS_SUB, TERM_TIMEOUT = 9, 10


def get_sim(name, ws, mf6, perlen):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
    return sim


def run_gwf(ws, mf6):
    sim = get_sim("gwf", ws, mf6, 1.0)
    flopy.mf6.ModflowIms(sim)
    for i, side in enumerate(sides):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{side}", save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, nrow=2, ncol=1, xorigin=float(i))
        flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
        flopy.mf6.ModflowGwfic(gwf, strt=1.0)
        flopy.mf6.ModflowGwfoc(
            gwf,
            budget_filerecord=f"gwf{side}.bud",
            head_filerecord=f"gwf{side}.hds",
            saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        )
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        exgmnamea="gwfl",
        exgmnameb="gwfr",
        nexg=2,
        auxiliary=["ANGLDEGX", "CDIST"],
        exchangedata=[
            ((0, r, 0), (0, r, 0), 1, 0.5, 0.5, 1.0, 0.0, 1.0) for r in range(2)
        ],
        save_flows=True,
    )
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


def circulate(ws):
    """Overwrite the flows in the budget files with the circulation."""
    for side, sign in zip(sides, (1.0, -1.0)):
        path = ws / f"gwf{side}.bud"
        cbc = flopy.utils.CellBudgetFile(path, precision="double")
        records = [
            (header["imeth"], int(pos))
            for header, pos in zip(cbc.recordarray, cbc.iposarray)
            if header["text"].strip() == b"FLOW-JA-FACE"
        ]
        cbc.close()
        assert [imeth for imeth, _ in records] == [1, 6]
        b = bytearray(path.read_bytes())

        # flow within the model, positive into each cell. connections are
        # (1, 1), (1, 2), (2, 2), (2, 1). up on the left, down on the right
        flowja = np.array([0.0, q, 0.0, -q]) * sign
        start = records[0][1]
        b[start : start + flowja.nbytes] = flowja.tobytes()

        # flow between the models, positive into this model. out of the left
        # model in the top row, into it in the bottom row. the record is
        # ndat, names of the last ndat - 1 columns, nlist, and the columns
        # of dtype for each connection
        dtype = [("node", "<i4"), ("node2", "<i4"), ("q", "<f8"), ("aux", "<f8", 2)]
        start = records[1][1] + 4 + 2 * 16 + 4
        flows = np.frombuffer(b, dtype, 2, start).copy()
        assert flows["node"].tolist() == flows["node2"].tolist() == [1, 2]
        flows["q"] = np.array([-q, q]) * sign
        b[start : start + flows.nbytes] = flows.tobytes()
        path.write_bytes(bytes(b))


def build_models(idx, test):
    name = cases[idx]
    mf6 = test.targets["mf6"]
    run_gwf(test.workspace / "gwf", mf6)
    circulate(test.workspace / "gwf")

    sim = get_sim(name, test.workspace, mf6, perlen[name])
    ems = flopy.mf6.ModflowEms(sim)
    names = [f"prt{side}" for side in sides]
    for i, side in enumerate(sides):
        prt = flopy.mf6.ModflowPrt(sim, modelname=names[i])
        flopy.mf6.ModflowPrtdis(prt, nrow=2, ncol=1, xorigin=float(i))
        flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
        if i == 0:
            flopy.mf6.ModflowPrtprp(
                prt,
                nreleasepts=1,
                packagedata=[(0, (0, 0, 0), *release[name], 0.5)],
                perioddata={0: ["FIRST"]},
            )
        flopy.mf6.ModflowPrtoc(
            prt,
            trackcsv_filerecord=f"{names[i]}.trk.csv",
            budgetcsv_filerecord=f"{names[i]}.bud.csv",
        )
        flopy.mf6.ModflowPrtfmi(
            prt,
            packagedata=[
                ("GWFHEAD", f"gwf/gwf{side}.hds"),
                ("GWFBUDGET", f"gwf/gwf{side}.bud"),
            ],
        )
    flopy.mf6.ModflowPrtprt(
        sim,
        exgtype="PRT6-PRT6",
        exgmnamea=names[0],
        exgmnameb=names[1],
        gwfmodelname1="gwfl",
        gwfmodelname2="gwfr",
        nexg=2,
        auxiliary=["IFLOWFACE1", "IFLOWFACE2"],
        exchangedata=[((0, r, 0), (0, r, 0), 3, 1) for r in range(2)],
    )
    sim.register_solution_package(ems, names)
    return sim


def check_output(idx, test):
    name = cases[idx]
    trks = []
    for i, side in enumerate(sides):
        trk = pd.read_csv(test.workspace / f"prt{side}.trk.csv")
        trk["side"] = side
        trks.append(trk)
        bud = pd.read_csv(test.workspace / f"prt{side}.bud.csv")
        assert np.allclose(bud["TOTAL_IN"], bud["TOTAL_OUT"]), bud
    trk = pd.concat(trks)
    exits = trk[trk.ireason == EXIT]
    terms = trk[trk.ireason == TERMINATE]
    assert len(terms) == 1, trk
    term = terms.iloc[0]
    lst = (test.workspace / "mfsim.lst").read_text()

    # the particle exits each cell in turn
    laps = exits.groupby(["side", "icell"]).size()
    assert len(laps) == 4 and laps.max() - laps.min() <= 1, laps
    if name == "orbitend":
        assert term.istatus == TERM_TIMEOUT and term.t == perlen[name], trk
        assert len(exits) > perlen[name] / LAP * 4 - 1, trk
        assert "closed loop" not in lst
    else:
        assert term.istatus == TERM_NO_EXITS_SUB, trk
        assert 4 <= len(exits) <= 5, trk
        assert "closed loop" in lst
    if name == "vertex":
        assert (trk.t == 0).all(), trk


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
    )
    test.run()
