"""
Test a PRT-PRT exchange between models that read flows from files.

Two GWF models are joined side by side by one or two GWF-GWF exchanges.
Each has a PRT model, and the PRT models are joined the same way. The PRT
models run twice, first in the same simulation as the GWF models, then
in their own simulation with flows from the GWF models' output files.
Expect the same tracks.

Flow is from left to right in the first stress period and from right to
left in the second, so particles cross the interface and come back. Flows
change between time steps due to storage. Conductivity differs by row, so
each connection has a different flow.

Error cases:
  nosave: SAVE_FLOWS is not set in the GWF-GWF exchange
  mixed: one PRT model reads flows from files, the other is coupled
    to a GWF model in the same simulation
  inactexg: the PRT-PRT exchange connects an inactive cell, which the
    GWF-GWF exchange does not
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

simname = "prtexgfmi"
nrow, ncol = 3, 4
nper, nstp, perlen = 2, 3, 4.0
sides = ["l", "r"]

# exchanges: the rows connected by each exchange
# inactive: column of an inactive cell in the first row of each model.
#   the cell is ahead of interface cells, so that reduced and user node
#   numbers differ
# prt_exchanges: the same as exchanges, for the PRT-PRT exchanges in
#   the last simulation, if different
# error: text expected in the output of the last simulation
CASES = {
    "one": {"exchanges": [[0, 1, 2]]},
    "inactive": {"exchanges": [[0, 1, 2]], "inactive": (1, 2)},
    "two": {"exchanges": [[0], [1, 2]]},
    "nosave": {"exchanges": [[0, 1, 2]], "error": "SAVE_FLOWS"},
    "mixed": {"exchanges": [[0, 1, 2]], "error": "BOTH"},
    "inactexg": {
        "exchanges": [[1, 2]],
        "prt_exchanges": [[0, 1, 2]],
        "inactive": (ncol - 1, 2),
        "error": "OUTSIDE ACTIVE GRID DOMAIN",
    },
}
cases = [f"{simname}_{k}" for k in CASES]


def get_case(name):
    return CASES[name[len(simname) + 1 :]]


def get_idomain(case, i):
    idomain = np.ones((1, nrow, ncol), dtype=int)
    if "inactive" in case:
        idomain[0, 0, case["inactive"][i]] = 0
    return idomain


def get_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(perlen, nstp, 1.0)] * nper)
    return sim


def add_gwf(sim, case, save_flows):
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    names = [f"gwf{side}" for side in sides]
    for i, name in enumerate(names):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
        flopy.mf6.ModflowGwfdis(
            gwf,
            nrow=nrow,
            ncol=ncol,
            xorigin=i * ncol,
            idomain=get_idomain(case, i),
        )
        flopy.mf6.ModflowGwfic(gwf, strt=0.5)
        flopy.mf6.ModflowGwfnpf(
            gwf,
            k=[[[1.0] * ncol, [0.8] * ncol, [0.6] * ncol]],
            save_saturation=True,
            save_specific_discharge=True,
        )
        flopy.mf6.ModflowGwfsto(gwf, ss=0.1, transient={0: True})
        col, iflowface = (0, 1) if i == 0 else (ncol - 1, 3)
        heads = (1.0, 0.0) if i == 0 else (0.0, 1.0)
        flopy.mf6.ModflowGwfchd(
            gwf,
            auxiliary=["IFLOWFACE"],
            stress_period_data={
                kper: [((0, r, col), heads[kper], iflowface) for r in range(nrow)]
                for kper in range(nper)
            },
        )
        flopy.mf6.ModflowGwfoc(
            gwf,
            budget_filerecord=f"{name}.bud",
            head_filerecord=f"{name}.hds",
            saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        )
    for i, rows in enumerate(case["exchanges"]):
        flopy.mf6.ModflowGwfgwf(
            sim,
            exgtype="GWF6-GWF6",
            exgmnamea=names[0],
            exgmnameb=names[1],
            nexg=len(rows),
            auxiliary=["ANGLDEGX", "CDIST"],
            exchangedata=[
                ((0, r, ncol - 1), (0, r, 0), 1, 0.5, 0.5, 1.0, 0.0, 1.0) for r in rows
            ],
            save_flows=save_flows,
            filename=f"{i}.gwfgwf",
        )
    sim.register_solution_package(ims, names)


def add_prt(sim, case, exchanges, from_files):
    ems = flopy.mf6.ModflowEms(sim)
    names = [f"prt{side}" for side in sides]
    for i, name in enumerate(names):
        prt = flopy.mf6.ModflowPrt(sim, modelname=name)
        flopy.mf6.ModflowPrtdis(
            prt,
            nrow=nrow,
            ncol=ncol,
            xorigin=i * ncol,
            idomain=get_idomain(case, i),
        )
        flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
        # one particle in each model, in each row
        releasepts = [
            (r, (0, r, 2 - i), 2.5 - i, nrow - r - 0.4, 0.5) for r in range(nrow)
        ]
        flopy.mf6.ModflowPrtprp(
            prt,
            nreleasepts=len(releasepts),
            packagedata=releasepts,
            perioddata={0: ["FIRST"]},
        )
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=f"{name}.trk.csv")
        gwfname = f"gwf{sides[i]}"
        if from_files[i]:
            flopy.mf6.ModflowPrtfmi(
                prt,
                packagedata=[
                    ("GWFHEAD", f"../{gwfname}.hds"),
                    ("GWFBUDGET", f"../{gwfname}.bud"),
                ],
            )
        else:
            flopy.mf6.ModflowGwfprt(
                sim,
                exgtype="GWF6-PRT6",
                exgmnamea=gwfname,
                exgmnameb=name,
                filename=f"{name}.gwfprt",
            )
    for i, rows in enumerate(exchanges):
        flopy.mf6.ModflowPrtprt(
            sim,
            exgtype="PRT6-PRT6",
            exgmnamea=names[0],
            exgmnameb=names[1],
            gwfmodelname1="gwfl",
            gwfmodelname2="gwfr",
            nexg=len(rows),
            auxiliary=["IFLOWFACE1", "IFLOWFACE2"],
            exchangedata=[((0, r, ncol - 1), (0, r, 0), 3, 1) for r in rows],
            filename=f"{i}.prtprt",
        )
    sim.register_solution_package(ems, names)


def build_models(idx, test):
    case = get_case(test.name)
    mf6 = test.targets["mf6"]
    ws = test.workspace

    coupled = get_sim(test.name, ws, mf6)
    add_gwf(coupled, case, save_flows="nosave" not in test.name)
    add_prt(coupled, case, case["exchanges"], from_files=(False, False))

    files = get_sim(test.name, ws / "files", mf6)
    mixed = "mixed" in test.name
    if mixed:
        add_gwf(files, case, save_flows=True)
    add_prt(
        files,
        case,
        case.get("prt_exchanges", case["exchanges"]),
        from_files=(True, not mixed),
    )
    return coupled, files


def read_tracks(ws, side):
    return pd.read_csv(ws / f"prt{side}.trk.csv")


def check_output(idx, test):
    case = get_case(test.name)
    # messages may be wrapped over several lines
    output = " ".join(" ".join(test.buffs[1]).split()).upper()
    if "error" in case:
        assert case["error"] in output, output
        return
    assert "THESE FLOWS ARE NOT USED" not in output

    coupled = [read_tracks(test.workspace, side) for side in sides]
    files = [read_tracks(test.workspace / "files", side) for side in sides]

    # model numbers differ, as the GWF models are in only one simulation
    for trk in coupled:
        trk["imdl"] -= len(sides)

    # particles from the left model cross to the right and come back, and
    # particles from the right model cross to the left
    left, right = coupled
    assert len(right[(right.imdl == 1) & (right.kper == 1)]) > 0
    assert len(left[(left.imdl == 1) & (left.kper == 2) & (left.ireason == 1)]) > 0
    assert len(left[left.imdl == 2]) > 0

    for expected, actual in zip(coupled, files):
        pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-8)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        xfail=[False, "error" in get_case(name)],
    )
    test.run()
