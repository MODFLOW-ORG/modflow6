"""
Tests upward flow through the water table.

The water table is in the lowest of three layers. With Newton, evapotranspiration
assigned to the dry cells in the top layer draws water up from the bottom layer. A
particle carried up by this flow terminates at the water table, as in MODPATH 7.

Without a sink in the dry cells, any upward flow through the water table is solver
error, and does not affect particles.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.mf6.utils import get_structured_faceflows
from flopy.utils import CellBudgetFile, HeadFile, PathlineFile
from flopy.utils.gridutil import get_disu_kwargs, get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtup"
cases = [f"{simname}_{c}" for c in ["dis", "disv", "disu", "tern", "face", "noise"]]

nlay, nrow, ncol = 3, 1, 10
delr = delc = 10.0
top = 30.0
botm = [20.0, 10.0, 0.0]
hleft, hright = 8.0, 7.0
perlen = 2000.0
porosity = 0.1

# evapotranspiration
surface = 12.0
depth = 10.0
rate = 5e-3

# release points
rcol = 2
rheights = [0.2, 0.5, 0.9, 1.0]

DROPPED, TERMINATE = 6, 3
TERM_BOUNDARY = 2
TERM_NO_EXITS = 5


def is_dis(name):
    return name.endswith(("dis", "face", "noise"))


def get_cellid(name, k, j):
    if name.endswith("disu"):
        return (k * ncol + j,)
    return (k, 0, j) if is_dis(name) else (k, j)


def add_dis(name, model):
    gwf = model.model_type == "gwf6"
    if is_dis(name):
        cls = flopy.mf6.ModflowGwfdis if gwf else flopy.mf6.ModflowPrtdis
        kwargs = {
            "nlay": nlay,
            "nrow": nrow,
            "ncol": ncol,
            "delr": delr,
            "delc": delc,
            "top": top,
            "botm": botm,
        }
    elif name.endswith("disu"):
        cls = flopy.mf6.ModflowGwfdisu if gwf else flopy.mf6.ModflowPrtdisu
        kwargs = get_disu_kwargs(
            nlay,
            nrow,
            ncol,
            np.full(ncol, delr),
            np.full(nrow, delc),
            top,
            botm,
            return_vertices=True,
        )
    else:
        cls = flopy.mf6.ModflowGwfdisv if gwf else flopy.mf6.ModflowPrtdisv
        kwargs = get_disv_kwargs(nlay, nrow, ncol, delr, delc, top, botm)
    cls(model, **kwargs)


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=gwf_name, save_flows=True, newtonoptions="NEWTON"
    )
    add_dis(name, gwf)
    # with low starting heads in the dry layers and loose solver settings,
    # some spurious upward flow remains
    noise = "noise" in name
    flopy.mf6.ModflowGwfic(gwf, strt=[7.0, 7.0, hleft] if noise else hleft)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,
        k=1.0,
        k33=0.1,
        save_saturation=True,
        save_specific_discharge=True,
    )
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [get_cellid(name, 2, 0), hleft],
            [get_cellid(name, 2, ncol - 1), hright],
        ],
    )
    if not noise:
        # iflowface is -1 for the top face, 0 for no face
        iflowface = -1 if "face" in name else 0
        flopy.mf6.ModflowGwfevt(
            gwf,
            auxiliary=["iflowface"],
            stress_period_data=[
                [get_cellid(name, 0, j), surface, rate, depth, iflowface]
                for j in range(1, ncol - 1)
            ],
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwf_name}.bud",
        head_filerecord=f"{gwf_name}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    if noise:
        flopy.mf6.ModflowIms(
            sim,
            outer_maximum=100,
            outer_dvclose=1.0,
            inner_dvclose=1.0,
            rcloserecord=0.1,
            inner_maximum=1,
            linear_acceleration="BICGSTAB",
        )
    else:
        flopy.mf6.ModflowIms(
            sim, complexity="complex", outer_dvclose=1e-9, inner_dvclose=1e-10
        )
    return sim


def build_prt_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    add_dis(name, prt)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    x, y = (rcol + 0.5) * delr, 0.5 * delc
    cellid = get_cellid(name, 2, rcol)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(rheights),
        packagedata=[(i, cellid, x, y, h) for i, h in enumerate(rheights)],
        local_z=True,
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dev_forceternary="tern" in name,
        exit_solve_tolerance=1e-10,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    gwf_name = get_model_name(name, "gwf")
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", f"../gwf/{gwf_name}.hds"),
            ("GWFBUDGET", f"../gwf/{gwf_name}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_mp7_sim(name, ws, mp7, gwf):
    dis = is_dis(name)
    cell = (2, 0, rcol) if dis else 2 * ncol + rcol
    partdata = flopy.modpath.ParticleData(
        partlocs=[cell] * len(rheights),
        structured=dis,
        localx=0.5,
        localy=0.5,
        localz=rheights,
    )
    mp7_name = get_model_name(name, "mp7")
    mp = flopy.modpath.Modpath7(
        modelname=mp7_name,
        flowmodel=gwf,
        exe_name=mp7,
        model_ws=ws,
        headfilename=f"../gwf/{gwf.name}.hds",
        budgetfilename=f"../gwf/{gwf.name}.bud",
    )
    flopy.modpath.Modpath7Bas(mp, porosity=porosity)
    flopy.modpath.Modpath7Sim(
        mp,
        simulationtype="pathline",
        trackingdirection="forward",
        weaksinkoption="pass_through",
        weaksourceoption="pass_through",
        stoptimeoption="total",
        particlegroups=[
            flopy.modpath.ParticleGroup(
                particledata=partdata, filename=f"{mp7_name}.sloc"
            )
        ],
    )
    return mp


def build_models(test):
    gwf_sim = build_gwf_sim(test.name, test.workspace / "gwf", test.targets["mf6"])
    prt_sim = build_prt_sim(test.name, test.workspace / "prt", test.targets["mf6"])
    if "noise" in test.name or "disu" in test.name:
        return gwf_sim, prt_sim
    mp7_sim = build_mp7_sim(
        test.name, test.workspace / "mp7", test.targets["mp7"], gwf_sim.get_model()
    )
    return gwf_sim, prt_sim, mp7_sim


def check_output(test):
    name = test.name
    gwf_name, prt_name, mp7_name = (
        get_model_name(name, m) for m in ("gwf", "prt", "mp7")
    )
    # the bottom layer's heads are the water table elevations
    head = HeadFile(test.workspace / "gwf" / f"{gwf_name}.hds").get_data()
    wt = head.reshape(nlay, ncol)[2]

    trk = pd.read_csv(test.workspace / "prt" / f"{prt_name}.trk.csv")
    assert not (trk.ireason == DROPPED).any()
    end = trk[trk.ireason == TERMINATE].sort_values("irpt")
    assert len(end) == len(rheights)
    cols = end.icell.to_numpy() - 2 * ncol - 1
    height = end.z.to_numpy() / wt[cols]

    if "noise" in name:
        bud = CellBudgetFile(test.workspace / "gwf" / f"{gwf_name}.bud")
        lower = get_structured_faceflows(
            bud.get_data(text="FLOW-JA-FACE")[0],
            grb_file=test.workspace / "gwf" / f"{gwf_name}.dis.grb",
        )[2]
        assert (lower[1, 0, 1:-1] < 0).all()  # upward

        # particles keep their height and leave the last cell with an exit
        assert (end.istatus == TERM_NO_EXITS).all()
        assert (cols == ncol - 1).all()
        assert np.allclose(height, rheights)
        return

    # particles rise to the water table and terminate there
    assert (end.istatus == TERM_BOUNDARY).all()
    assert np.allclose(height, 1.0)

    # higher particles terminate sooner, and one released
    # at the water table terminates immediately
    assert (np.diff(end.t) < 0).all()
    assert end.t.iloc[-1] == 0.0

    if "disu" in name:
        return

    mp7 = PathlineFile(test.workspace / "mp7" / f"{mp7_name}.mppth").get_alldata()
    mp7 = pd.concat([pd.DataFrame(p).tail(1) for p in mp7])
    for c, m in {"t": "time", "x": "x", "y": "y", "z": "z"}.items():
        assert np.allclose(end[c], mp7[m], rtol=1e-4), f"{c}\n{end}\n{mp7}"


@pytest.mark.parametrize(
    "name",
    [
        pytest.param(c, marks=pytest.mark.developmode) if c.endswith("_disu") else c
        for c in cases
    ],
)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=build_models,
        check=check_output,
        targets=targets,
        compare=None,
    )
    test.run()
