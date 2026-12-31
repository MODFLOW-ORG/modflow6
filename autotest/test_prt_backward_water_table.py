"""
Test backward tracking at the water table.

All cases are a one-row strip of uniform recharge N, with no flow at
x = 0 and a constant head at the right end, or a closed box. K is high,
so the saturated thickness b is close to uniform and the paths can be
worked out. Recharge is assigned to the top face of the top layer.

Cases:

- dry: the water table is in layer 2, under a dry layer, so recharge
  crosses the dry layer. A backward particle should end at the water
  table, where the recharge entered the water.
- disv: the same on a vertex grid, with the ternary method.
- wet: the water table in layer 2 is under a perched, wet layer 1. The
  particle should pass into layer 1 and end at its water table.
- recharge: recharge raises the water table of a closed box. Particles
  that entered the water as recharge should end at the water table.
- gap: the same rise in one time step, after a period without recharge.
  The water table jumps to its new height at the start of the step, so
  no forward track ends in part of the newly saturated zone. Particles
  from there should end when the recharge began.
- stay: the gap case with DRY_TRACKING_METHOD STAY, a small flow along the
  strip, and one more particle released above the highest water table. That
  particle was never in the water, so it should be held until the start of
  the simulation. The others should end as in the gap case.
- lateral: a well at the left end raises the water table of a closed
  box. No water enters through the water table, so no track ends there.
- noflow: one active cell, so there is no flow between cells. Recharge
  raises the water table, a well lowers it, then there is no flow. A
  particle released above the water table at the end is in a cell with no
  exit face, and follows DRY_TRACKING_METHOD.
- source: the same with a small source in the cell in the last period.
  The source supplies all the water in the cell, so the particle
  terminates where it is released, with any DRY_TRACKING_METHOD.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtbkwt"
noflow = ("dropn", "stopn", "stayn")
source = ("drops", "stops", "stays")
cases = [
    f"{simname}{s}"
    for s in ("dry", "disv", "wet", "rch", "gap", "gap2", "stay", "lat")
    + noflow
    + source
]

nlay, nrow, ncol = 2, 1, 20
delr, delc = 10.0, 1.0
top, botm = 20.0, [10.0, 0.0]
N = 0.01
porosity = 0.1
k = 1e5

# steady cases
b = 8.0
x0, z0 = 155.0, 4.0
perlen = 10000.0

# k33 in layer 1 for the perched case, and the layer 1 thickness it gives
k33_perched = 0.02

# transient cases: the water table rises from b0 to b1 (or b1_ml across layers)
b0, b1, b1_ml = 2.0, 8.0, 15.0
rise_time = (b1 - b0) * porosity / N
rise_time_ml = (b1_ml - b0) * porosity / N
nstp = 60
ztransient = np.arange(0.25, b1, 0.5)
zheld = 9.0  # above the water table throughout
qthrough = 1e-3
zdry = 5.0  # above the water table only after the well lowers it
qsource = 1e-4
zmultilayer = [0.5, 1.5, 3.0, 6.0, 9.0, 11.0, 13.5]

DROPPED = 6
BOUNDARY, NO_EXIT, INACTIVE, TIMEOUT = 2, 5, 7, 10


def is_transient(name):
    return name.endswith(("rch", "gap", "gap2", "stay", "lat") + noflow + source)


def dry_tracking_method(name):
    if name.endswith("stay"):
        return "STAY"
    if name.endswith(noflow + source):
        return name.removeprefix(simname)[:-1].upper()
    return None


def is_disv(name):
    return name.endswith("disv")


def cellid(name, lay, col):
    return (lay, col) if is_disv(name) else (lay, 0, col)


def add_dis(model, name):
    """Add a structured or vertex grid to a GWF or PRT model."""
    mtype = model.model_type.replace("6", "")
    idomain = np.ones((nlay, nrow, ncol), dtype=int)
    if name.endswith(noflow + source):
        idomain[:] = 0
        idomain[1, 0, 15] = 1
    if is_disv(name):
        cls = getattr(flopy.mf6, f"Modflow{mtype.capitalize()}disv")
        kwargs = get_disv_kwargs(nlay, nrow, ncol, delr, delc, top, botm)
        cls(model, **kwargs)
    else:
        cls = getattr(flopy.mf6, f"Modflow{mtype.capitalize()}dis")
        cls(
            model,
            nlay=nlay,
            nrow=nrow,
            ncol=ncol,
            delr=delr,
            delc=delc,
            top=top,
            botm=botm,
            idomain=idomain,
        )


def periods(name):
    if name.endswith("gap2"):
        return [(rise_time_ml, 1, 1.0)] * 2
    if name.endswith(("gap", "stay")):
        return [(rise_time, 1, 1.0)] * 2
    if name.endswith(noflow + source):
        return [(rise_time, 1, 1.0)] * 3
    return [(rise_time, nstp, 1.0)] if is_transient(name) else [(perlen, 1, 1.0)]


def releasepts(name):
    if name.endswith("gap2"):
        return [
            [i, cellid(name, 0 if z > botm[0] else 1, 15), x0, 0.5, z]
            for i, z in enumerate(zmultilayer)
        ]
    if name.endswith(noflow + source):
        return [[0, cellid(name, 1, 15), x0, 0.5, zdry]]
    if is_transient(name):
        zrpts = [*ztransient, zheld] if name.endswith("stay") else ztransient
        return [[i, cellid(name, 1, 15), x0, 0.5, z] for i, z in enumerate(zrpts)]
    return [[0, cellid(name, 1, 15), x0, 0.5, z0]]


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(periods(name)), perioddata=periods(name))
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        rcloserecord=1e-8,
        outer_maximum=500,
        inner_maximum=200,
        linear_acceleration="BICGSTAB",
    )
    gwf_name = get_model_name(name, "gwf")
    wet = name.endswith("wet")
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=gwf_name,
        save_flows=True,
        newtonoptions=None if wet else "NEWTON",
    )
    add_dis(gwf, name)
    strt = b0 if is_transient(name) else ([12.0, b] if wet else b)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,
        k=[1e-9, k] if wet else k,
        k33=[k33_perched, k] if wet else k,
        perched=wet or None,
        save_specific_discharge=True,
        save_saturation=True,
    )
    if is_transient(name):
        flopy.mf6.ModflowGwfsto(
            gwf, iconvert=1, ss=0.0, sy=porosity, transient={0: True}
        )
    else:
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=[[cellid(name, 1, ncol - 1), b]]
        )
    if name.endswith("lat"):
        flopy.mf6.ModflowGwfwel(
            gwf, stress_period_data=[[cellid(name, 1, 0), N * ncol * delr * delc]]
        )
    else:
        recharge = {
            int(name.endswith(("gap", "gap2", "stay"))): [
                [cellid(name, 0, j), N, -1] for j in range(ncol)
            ]
        }
        if name.endswith(noflow + source):
            recharge = {0: [[cellid(name, 1, 15), N, -1]], 1: []}
        flopy.mf6.ModflowGwfrch(
            gwf, auxiliary=["iflowface"], stress_period_data=recharge
        )
    if name.endswith("stay"):
        flopy.mf6.ModflowGwfwel(
            gwf,
            stress_period_data=[
                [cellid(name, 1, 0), qthrough],
                [cellid(name, 1, ncol - 1), -qthrough],
            ],
        )
    if name.endswith(noflow + source):
        cell = cellid(name, 1, 15)
        qlast = qsource if name.endswith(source) else 0.0
        flopy.mf6.ModflowGwfwel(
            gwf,
            stress_period_data={
                1: [[cell, -N * delr * delc]],
                2: [[cell, qlast]],
            },
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(
        sim, backward=True, nper=len(periods(name)), perioddata=periods(name)
    )
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    add_dis(prt, name)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    rpts = releasepts(name)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(rpts),
        packagedata=rpts,
        nreleasetimes=1,
        releasetimes=[(sum(perlen for perlen, *_ in periods(name)),)],
        exit_solve_tolerance=1e-8,
        dry_tracking_method=dry_tracking_method(name),
        dev_forceternary=is_disv(name),
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        trackcsv_filerecord=[f"{prt_name}.trk.csv"],
        track_release=True,
        track_terminate=True,
        track_watertable=True,
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(idx, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    return (
        build_gwf_sim(test.name, gwf_ws, mf6),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6),
    )


def check_output(idx, test):
    name = test.name
    heads = flopy.utils.HeadFile(
        test.workspace / "gwf" / f"{get_model_name(name, 'gwf')}.hds"
    ).get_alldata()
    heads = heads.reshape(len(heads), nlay, ncol)
    pls = pd.read_csv(test.workspace / "prt" / f"{get_model_name(name, 'prt')}.trk.csv")
    pls["travel"] = pls.trelease - pls.t
    ends = pls[pls.ireason == 3].set_index("irpt").sort_index()
    drops = pls[pls.ireason == DROPPED]

    # travel time and place of reaching the layer 2 water table, steady flow
    t_wt = porosity * b / N * np.log(b / z0)
    x_wt = x0 * z0 / b

    if name.endswith(("dry", "disv")):
        assert np.all(heads[-1, 0] < botm[0]), "layer 1 should be dry"
        end = ends.loc[1]
        assert end.istatus == BOUNDARY
        assert end.ilay == 2
        assert np.allclose([end.travel, end.x, end.z], [t_wt, x_wt, b], rtol=1e-3)
        assert len(drops) == 1
    elif name.endswith("wet"):
        b_perched = heads[-1, 0, 5] - botm[0]
        assert 0 < b_perched < top - botm[0], "layer 1 should be perched"
        end = ends.loc[1]
        assert end.istatus == BOUNDARY
        assert end.ilay == 1
        # flow in layer 1 is straight down
        t_end = t_wt + porosity * b_perched / N
        z_end = botm[0] + b_perched
        assert np.allclose([end.travel, end.x, end.z], [t_end, x_wt, z_end], rtol=1e-3)
        # through the water table in layer 2, then in layer 1
        assert np.allclose(drops.travel, [t_wt, t_end], rtol=1e-3)
    elif name.endswith("rch"):
        assert np.allclose(heads[-1, 1], b1, atol=1e-3)
        # z * b is constant along a track, so a particle meets the water
        # table at sqrt(z * b1), or not at all if that is below b0
        b_end = np.sqrt(ztransient * b1)
        t_end = (b1 - b_end) * porosity / N
        entered = b_end > b0
        assert 0 < entered.sum() < len(entered)
        dt = rise_time / nstp
        assert (ends.istatus[entered] == BOUNDARY).all()
        assert np.allclose(ends.travel[entered], t_end[entered], atol=2 * dt)
        assert (ends.istatus[~entered] != BOUNDARY).all()
    elif name.endswith(("gap", "stay")):
        if name.endswith("stay"):
            held = ends.iloc[-1]
            ends = ends.iloc[:-1]
            assert held.istatus == TIMEOUT
            assert np.allclose([held.t, held.x, held.z], [0.0, x0, zheld])
        assert np.allclose(heads[-1, 1], b1, atol=1e-3)
        # backward, a particle rises in proportion to its height, and the
        # water table falls from b1 to b0 when the recharge began
        rise = np.exp(rise_time * N / (porosity * b1))
        t_end = porosity * b1 / N * np.log(b1 / ztransient)
        entered = ztransient * rise > b0
        gap = entered & (ztransient * rise < b1)
        assert 0 < gap.sum() < entered.sum() < len(entered)
        assert (ends.istatus[entered] == BOUNDARY).all()
        t_end = np.minimum(t_end, rise_time)
        assert np.allclose(ends.travel[entered], t_end[entered], rtol=1e-3)
        assert (ends.istatus[~entered] != BOUNDARY).all()
        assert len(drops[drops.irpt.isin(ends.index[gap])]) == 0
    elif name.endswith("gap2"):
        assert np.all(heads[0, 0] < botm[0]), "layer 1 should be dry in step 1"
        assert np.allclose(heads[0, 1], b0, atol=1e-3)
        assert np.allclose(heads[-1, 0], b1_ml, atol=1e-3)
        # Particles in layer 2 left above b0 when the water table jumps down
        # from layer 1 to layer 2 must terminate at BOUNDARY without dropping.
        lay2_gap = ends[(ends.ilay == 2) & (ends.istatus == BOUNDARY)]
        assert len(lay2_gap) >= 2
        assert np.allclose(lay2_gap.t, rise_time_ml, rtol=1e-3)
        assert len(drops[drops.irpt.isin(lay2_gap.index)]) == 0
        # Deep particles that stay below b0 do not terminate at BOUNDARY
        assert ends.loc[1].istatus == NO_EXIT
    elif name.endswith(noflow + source):
        assert np.allclose(heads[:, 1, 15], [b1, b0, b0], atol=1e-2)
        method = dry_tracking_method(name)
        end = ends.loc[1]
        if name.endswith(source):
            assert end.istatus == NO_EXIT
            assert np.allclose([end.travel, end.x, end.z], [0.0, x0, zdry])
            assert drops.empty
        elif method == "DROP":
            # there is no exit face at the water table either
            assert end.istatus == NO_EXIT
            assert np.allclose([end.travel, end.x, end.z], [0.0, x0, b0], atol=1e-3)
            assert len(drops) == 1
        elif method == "STOP":
            assert end.istatus == INACTIVE
            assert np.allclose([end.travel, end.x, end.z], [0.0, x0, zdry])
            assert drops.empty
        else:
            # held until the first period, then follows the recharge back up
            assert end.istatus == BOUNDARY
            travel = 2 * rise_time + porosity * b1 / N * np.log(b1 / zdry)
            assert np.allclose([end.travel, end.x, end.z], [travel, x0, b1], rtol=1e-3)
            assert np.allclose(drops.travel, [travel], rtol=1e-3)
    else:
        assert np.allclose(heads[-1, 1], b1, atol=1e-2)
        assert not (ends.istatus == BOUNDARY).any()
        assert len(drops) > 0
        assert (ends.x < x0).all()


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
    )
    test.run()
