"""
Tests upward flow through the water table.

The water table is in the lower of two layers. With Newton, evapotranspiration
assigned to the dry upper cells draws water up from the cells below. A particle
carried up by this flow terminates at the water table, as in MODPATH 7.

Upward flow that is a negligible part of a cell's flow, which can be due to
solver error, does not affect particles.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils import HeadFile, PathlineFile
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtup"
cases = [f"{simname}_{c}" for c in ["dis", "disv", "tern", "small"]]

nlay, nrow, ncol = 2, 1, 10
delr = delc = 10.0
top = 20.0
botm = [10.0, 0.0]
hleft, hright = 8.0, 7.0
perlen = 2000.0
porosity = 0.1

# evapotranspiration
surface = 12.0
depth = 10.0
rate = 5e-3
rate_small = 1e-6

# release points
rcol = 2
rheights = [0.2, 0.5, 0.9, 1.0]

DROPPED, TERMINATE = 6, 3
TERM_BOUNDARY = 2
TERM_NO_EXITS = 5


def is_dis(name):
    return name.endswith(("dis", "small"))


def get_cellid(name, k, j):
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
    flopy.mf6.ModflowGwfic(gwf, strt=hleft)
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
            [get_cellid(name, 1, 0), hleft],
            [get_cellid(name, 1, ncol - 1), hright],
        ],
    )
    r = rate_small if "small" in name else rate
    flopy.mf6.ModflowGwfevt(
        gwf,
        stress_period_data=[
            [get_cellid(name, 0, j), surface, r, depth] for j in range(1, ncol - 1)
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwf_name}.bud",
        head_filerecord=f"{gwf_name}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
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
    cellid = get_cellid(name, 1, rcol)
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
    cell = (1, 0, rcol) if dis else ncol + rcol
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
    if "small" in test.name:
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
    # the lower layer's heads are the water table elevations
    head = HeadFile(test.workspace / "gwf" / f"{gwf_name}.hds").get_data()
    wt = head.reshape(nlay, ncol)[1]

    trk = pd.read_csv(test.workspace / "prt" / f"{prt_name}.trk.csv")
    assert not (trk.ireason == DROPPED).any()
    end = trk[trk.ireason == TERMINATE].sort_values("irpt")
    assert len(end) == len(rheights)
    cols = end.icell.to_numpy() - ncol - 1
    height = end.z.to_numpy() / wt[cols]

    if "small" in name:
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

    mp7 = PathlineFile(test.workspace / "mp7" / f"{mp7_name}.mppth").get_alldata()
    mp7 = pd.concat([pd.DataFrame(p).tail(1) for p in mp7])
    for c, m in {"t": "time", "x": "x", "y": "y", "z": "z"}.items():
        assert np.allclose(end[c], mp7[m], rtol=1e-4), f"{c}\n{end}\n{mp7}"


@pytest.mark.parametrize("name", cases)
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
