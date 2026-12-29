"""
Compares PRT with MODPATH 7 in cells containing the water table.

Flow is horizontal, through the lower of two layers. The upper layer is
dry. The head changes between two steady-state stress periods.

A particle's height is considered relative to the saturated thickness, 0
at the cell bottom and 1 at the water table. Both programs keep relative
height as a particle moves between cells. They differ in two ways:

- When the water table moves, MODPATH 7 keeps relative height, so that
  particles move up or down with the water table. PRT keeps elevation.
  If this leaves a particle above the water table, PRT by default drops
  it to the water table.
- When a release point is draped, MODPATH 7 keeps the relative height
  given for the original cell. PRT releases at the water table if the
  release point is above it.

Vertical position has no effect on horizontal velocity here, so x agrees
in all cases.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils import HeadFile, PathlineFile
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "mp7wt"
# change in head in the second stress period
dheads = {"steady": 0.0, "rise": 1.5, "fall": -3.0, "drape": 1.5}
cases = [f"{simname}_{c}" for c in dheads]

nlay, nrow, ncol = 2, 1, 10
delr = delc = 10.0
top = 20.0
botm = [10.0, 0.0]
hleft, hright = 8.0, 7.0
perlen = 100.0
porosity = 0.1
tdis_rc = [(perlen, 1, 1.0)] * 2

# release points
rcol = 2
rheights = [0.2, 0.5, 0.9]

# times at which to compare, two in each stress period
times = [0.25 * perlen, 0.75 * perlen, 1.25 * perlen, 1.75 * perlen]

# event reasons
USERTIME, DROPPED = 5, 6

mtypes = "gwf", "prt", "mp7"


def get_case(name):
    return name.split("_")[-1]


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(tdis_rc), perioddata=tdis_rc)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hleft)
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=1, k=1.0, save_saturation=True, save_specific_discharge=True
    )
    dhead = dheads[get_case(name)]
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            iper: [[(1, 0, 0), hleft + dh], [(1, 0, ncol - 1), hright + dh]]
            for iper, dh in enumerate([0.0, dhead])
        },
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwf_name}.bud",
        head_filerecord=f"{gwf_name}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    return sim


def build_prt_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(tdis_rc), perioddata=tdis_rc)
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    drape = get_case(name) == "drape"
    cellid = (0 if drape else 1, 0, rcol)
    x, y = (rcol + 0.5) * delr, 0.5 * delc
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(rheights),
        packagedata=[(i, cellid, x, y, h) for i, h in enumerate(rheights)],
        local_z=True,
        drape=drape,
        nreleasetimes=1,
        releasetimes=[(0.0,)],
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        trackcsv_filerecord=[f"{prt_name}.trk.csv"],
        ntracktimes=len(times),
        tracktimes=[(t,) for t in times],
    )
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
    drape = get_case(name) == "drape"
    partdata = flopy.modpath.ParticleData(
        partlocs=[(0 if drape else 1, 0, rcol)] * len(rheights),
        structured=True,
        localx=0.5,
        localy=0.5,
        localz=rheights,
        drape=int(drape),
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
        simulationtype="combined",
        trackingdirection="forward",
        weaksinkoption="pass_through",
        weaksourceoption="pass_through",
        stoptimeoption="total",
        timepointdata=[len(times), times],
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
    mp7_sim = build_mp7_sim(
        test.name, test.workspace / "mp7", test.targets["mp7"], gwf_sim.get_model()
    )
    return gwf_sim, prt_sim, mp7_sim


def check_output(test):
    name = test.name
    case = get_case(name)
    gwf_name, prt_name, mp7_name = (get_model_name(name, m) for m in mtypes)

    # load tracks and select the comparison times
    prt = pd.read_csv(test.workspace / "prt" / f"{prt_name}.trk.csv")
    mp7 = PathlineFile(test.workspace / "mp7" / f"{mp7_name}.mppth")
    mp7 = pd.concat([pd.DataFrame(p) for p in mp7.get_alldata()])
    drops = prt[prt.ireason == DROPPED]
    prt = prt[prt.ireason == USERTIME].sort_values(["irpt", "t"])
    mp7 = mp7[mp7.time.isin(times)].sort_values(["particleid", "time"])
    shape = len(rheights), len(times)
    prt_x, prt_z = (prt[c].to_numpy().reshape(shape) for c in "xz")
    mp7_x, mp7_z = (mp7[c].to_numpy().reshape(shape) for c in "xz")

    # all particles follow the same path in map view
    assert np.allclose(prt_x, mp7_x, atol=1e-4)
    assert np.allclose(prt_x, prt_x[0])

    # the lower layer's bottom elevation is 0, so its
    # saturated thickness is equal to the head
    hds = HeadFile(test.workspace / "gwf" / f"{gwf_name}.hds")
    thickness = hds.get_alldata()[:, 1, 0, :]
    periods = [int(t // perlen) for t in times]
    cols = (prt_x[0] // delr).astype(int)
    assert len(set(cols)) > 1
    sat = thickness[periods, cols]

    # MODPATH 7 keeps relative height throughout
    h = np.array(rheights)
    assert np.allclose(mp7_z, np.outer(h, sat), atol=1e-4)

    # PRT keeps relative height within a stress period and elevation from one
    # to the next. the particles are in the same cell at the second and third
    # comparison times, before and after the head changes.
    assert cols[1] == cols[2]
    h1 = np.ones_like(h) if case == "drape" else h
    h2 = h1 * sat[1] / sat[2]
    dry = h2 > 1.0
    h2 = np.minimum(h2, 1.0)
    prt_h = np.column_stack([h1, h1, h2, h2])
    assert np.allclose(prt_z, prt_h * sat, atol=1e-4)

    # particles left above the water table are dropped to it
    assert dry.any() == (case == "fall")
    assert not dry.all()
    assert (drops.irpt - 1).tolist() == np.flatnonzero(dry).tolist()
    assert np.allclose(drops.t, perlen)
    assert np.allclose(drops.z, sat[2], atol=1e-4)

    # the programs agree when the water table is still and no
    # release point is draped
    if case == "steady":
        assert np.allclose(prt_z, mp7_z, atol=1e-4)
    else:
        assert not np.isclose(prt_z[:, 2:], mp7_z[:, 2:], atol=1e-1).any()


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
