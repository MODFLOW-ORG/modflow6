"""
Test PRT-PRT exchange scenarios with one particle each.

Each case links flow and tracking models in a row. Each model
has one layer, one row and two columns of unit cells. The first
model has a CHD on the west face of its first cell, the last a
CHD on the east face of its last cell. Consecutive models are
connected through the east face of the first model's last cell
and the west face of the next model's first cell.

Each case checks where the particle terminates.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

simname = "prtprtc"
porosity = 0.1

# Each case gives the CHD heads in the first and last model and
# the release model and point (model coordinates), and expects
# termination in a given model at a given point.
CASES = {
    # flow from model 1 to model 2, particle crosses from 1 to 2
    "forward": {
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (1, (2.0, 0.5, 0.5)),
    },
    # flow from model 2 to model 1, particle in model 1 moves
    # away from the interface and leaves through the west CHD
    "sign": {
        "heads": (-1.0, 2.0),
        "release": (0, (0, 0, 1), (1.75, 0.5, 0.5)),
        "expect": (0, (0.0, 0.5, 0.5)),
    },
}
cases = [f"{simname}{k}" for k in CASES]


def mname(name, kind, i):
    return f"{name[len(simname) :]}{kind}{i}"


def build_models(idx, test):
    name = cases[idx]
    case = CASES[name[len(simname) :]]
    nmodels = case.get("nmodels", 2)
    hfirst, hlast = case["heads"]

    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])
    ims = flopy.mf6.ModflowIms(
        sim,
        pname="ims",
        complexity="simple",
        outer_dvclose=1e-8,
        inner_dvclose=1e-8,
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{name}.ems")

    dis = {
        "nlay": 1,
        "nrow": 1,
        "ncol": 2,
        "delr": 1.0,
        "delc": 1.0,
        "top": 1.0,
        "botm": [0.0],
    }
    gwfs, prts = [], []
    for i in range(nmodels):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=mname(name, "gwf", i))
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf, strt=0.0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
        chd = []
        if i == 0:
            chd.append([(0, 0, 0), hfirst, 1])
        if i == nmodels - 1:
            chd.append([(0, 0, 1), hlast, 3])
        if chd:
            flopy.mf6.ModflowGwfchd(
                gwf, stress_period_data=chd, auxiliary=["IFLOWFACE"]
            )
        gwfs.append(gwf)

        prt = flopy.mf6.ModflowPrt(sim, modelname=mname(name, "prt", i))
        flopy.mf6.ModflowPrtdis(prt, **dis)
        flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
        irel, cellid, (x, y, z) = case["release"]
        if irel == i:
            flopy.mf6.ModflowPrtprp(
                prt,
                nreleasepts=1,
                packagedata=[(0, cellid, x, y, z)],
                perioddata={0: ["FIRST"]},
                extend_tracking=True,
            )
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=f"{prt.name}.trk.csv")
        flopy.mf6.ModflowGwfprt(
            sim,
            exgtype="GWF6-PRT6",
            exgmnamea=gwf.name,
            exgmnameb=prt.name,
            filename=f"{gwf.name}.gwfprt",
        )
        prts.append(prt)

    for i in range(nmodels - 1):
        flopy.mf6.ModflowGwfgwf(
            sim,
            exgtype="GWF6-GWF6",
            nexg=1,
            exgmnamea=gwfs[i].name,
            exgmnameb=gwfs[i + 1].name,
            exchangedata=[((0, 0, 1), (0, 0, 0), 1, 0.5, 0.5, 1.0)],
            filename=f"{name}{i}.gwfgwf",
        )
        flopy.mf6.ModflowPrtprt(
            sim,
            exgtype="PRT6-PRT6",
            nexg=1,
            exgmnamea=prts[i].name,
            exgmnameb=prts[i + 1].name,
            gwfmodelname1=gwfs[i].name,
            gwfmodelname2=gwfs[i + 1].name,
            auxiliary=["IFLOWFACE1", "IFLOWFACE2"],
            exchangedata=[((0, 0, 1), (0, 0, 0), 1, 3, 1)],
            filename=f"{name}{i}.prtprt",
        )

    sim.register_solution_package(ims, [g.name for g in gwfs])
    sim.register_solution_package(ems, [p.name for p in prts])
    return sim


def check_output(idx, test):
    name = cases[idx]
    case = CASES[name[len(simname) :]]
    ws = Path(test.workspace)
    trks = []
    for i in range(case.get("nmodels", 2)):
        trk = pd.read_csv(ws / f"{mname(name, 'prt', i)}.trk.csv")
        trk["model"] = i
        trks.append(trk)
    trk = pd.concat(trks)
    terms = trk[trk.ireason == 3]
    assert len(terms) == 1, terms
    imdl, xyz = case["expect"]
    term = terms.iloc[0]
    assert term.model == imdl, terms
    assert np.allclose([term.x, term.y, term.z], xyz), terms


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
