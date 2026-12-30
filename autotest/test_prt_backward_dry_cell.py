"""
Test backward tracking where water passes through a dry cell.

A one-row strip with three layers. The water table falls from layer 2 into
layer 3 along the row, so the last wet cell of layer 2 loses water sideways
to a dry cell, where it falls to the water table. Particles leaving the wet
cell at different heights land at the same point, so a backward particle
can't tell which path it is on, but it should follow one of them.

Layer 1 is dry. Recharge enters it near the right end, and crosses two dry
layers to the water table. A well injects water into the cell containing the
water table there, making it a weak source.

- A particle tracked forward through the dry cell, then back, should reach
  the left end, where the water entered. Tracked forward from there, it
  should return to the same point.
- A particle that reaches the water table partway across the dry column
  should also reach the left end.
- A particle that came from the recharge should end at the water table, and
  report passing through the weak source once, before it terminates.
- With DRY_TRACKING_METHOD STOP, the first two should end at the water table.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtbkdry"
cases = [f"{simname}{s}" for s in ("dis", "disv", "stop", "stay")]

nlay, nrow, ncol = 3, 1, 20
delr, delc = 10.0, 1.0
top, botm = 30.0, [20.0, 10.0, 0.0]
porosity = 0.1
h0, h1 = 14.0, 4.0
jrch, N = 17, 0.001
qwel = 0.001

# forward release point, near the water table, and travel time
start = (15.0, 0.3, 13.5)
duration = 360.0

TERMINATE, WEAKSINK, DROPPED = 3, 4, 6
BOUNDARY, NO_EXIT, INACTIVE, TIMEOUT = 2, 5, 7, 10


def is_disv(name):
    return name.endswith("disv")


def cellid(name, lay, col):
    return (lay, col) if is_disv(name) else (lay, 0, col)


def add_dis(model, name):
    """Add a structured or vertex grid to a GWF or PRT model."""
    mtype = model.model_type.replace("6", "").capitalize()
    if is_disv(name):
        kwargs = get_disv_kwargs(nlay, nrow, ncol, delr, delc, top, botm)
        getattr(flopy.mf6, f"Modflow{mtype}disv")(model, **kwargs)
    else:
        getattr(flopy.mf6, f"Modflow{mtype}dis")(
            model,
            nlay=nlay,
            nrow=nrow,
            ncol=ncol,
            delr=delr,
            delc=delc,
            top=top,
            botm=botm,
        )


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(1000.0, 1, 1.0)])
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
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=gwf_name, save_flows=True, newtonoptions="NEWTON"
    )
    add_dis(gwf, name)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,
        k=1.0,
        k33=0.01,
        save_specific_discharge=True,
        save_saturation=True,
    )
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [cellid(name, 1, 0), h0],
            [cellid(name, 2, 0), h0],
            [cellid(name, 2, ncol - 1), h1],
        ],
    )
    flopy.mf6.ModflowGwfrch(
        gwf,
        auxiliary=["iflowface"],
        stress_period_data=[[cellid(name, 0, jrch), N, -1]],
    )
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[cellid(name, 2, jrch), qwel]])
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def track(test, direction, points, stoptime=None):
    """Track particles from points (layer, x, y, z). Return their tracks."""
    name = test.name
    gwf_ws = test.workspace / "gwf"
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    ws = test.workspace / direction
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=test.targets["mf6"], sim_ws=ws)
    flopy.mf6.ModflowTdis(
        sim, backward=direction == "back", perioddata=[(1000.0, 1, 1.0)]
    )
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
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(points),
        packagedata=[
            [i, cellid(name, lay, int(x // delr)), x, y, z]
            for i, (lay, x, y, z) in enumerate(points)
        ],
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-10,
        stoptime=stoptime,
        dry_tracking_method=(
            "STOP"
            if name.endswith("stop")
            else ("STAY" if name.endswith("stay") else None)
        ),
        dev_forceternary=is_disv(name),
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    sim.write_simulation(silent=True)
    success, buff = sim.run_simulation(silent=True)
    assert success, "\n".join(buff[-20:])
    pls = pd.read_csv(ws / f"{prt_name}.trk.csv")
    return [trk for _, trk in pls.groupby("irpt")]


def check_output(idx, test):
    name = test.name
    gwf_name = get_model_name(name, "gwf")
    heads = flopy.utils.HeadFile(test.workspace / "gwf" / f"{gwf_name}.hds")
    heads = heads.get_data().reshape(nlay, ncol)
    assert np.all(heads[0] < botm[0]), "layer 1 should be dry"
    jdry = int(np.argmax(heads[1] < botm[1]))  # first dry column in layer 2
    assert 2 < jdry < jrch
    xdry = jdry * delr

    # a point on the water table in the recharge column, from above
    recharged = (2, jrch * delr + 5.0, 0.3, heads[2, jrch] - 0.01)
    # a point that leads to the water table inside the dry column
    partway = (2, xdry + 9.0, 0.3, heads[2, jdry] - 0.01)

    if name.endswith("stop"):
        for end in [trk.iloc[-1] for trk in track(test, "back", [partway])]:
            assert end.istatus == INACTIVE
            assert end.ilay == 3
            assert xdry < end.x < xdry + delr
        return

    if name.endswith("stay"):
        (trk,) = track(test, "back", [partway])
        drop = trk[trk.ireason == DROPPED]
        assert len(drop) == 1
        assert drop.iloc[0].ilay == 2
        assert drop.iloc[0].icell == ncol + jdry + 1
        assert np.isclose(drop.iloc[0].z, botm[1])
        assert drop.iloc[0].t > 0.0
        assert xdry < drop.iloc[0].x < xdry + delr
        end = trk.iloc[-1]
        assert end.istatus == NO_EXIT
        assert end.ilay == 2
        assert end.icell == ncol + jdry + 1
        assert np.isclose(end.z, botm[1])
        assert np.isclose(end.t, 0.0)
        assert np.isclose(end.x, drop.iloc[0].x)
        return

    (fwd,) = track(test, "fwd", [(1, *start)], duration)
    assert ((fwd.ilay == 2) & (fwd.icell == ncol + jdry + 1)).any()
    end = fwd.iloc[-1]
    assert end.istatus == TIMEOUT
    assert end.ilay == 3

    backs = track(test, "back", [(2, end.x, end.y, end.z), partway, recharged])
    for back in backs[:2]:
        origin = back.iloc[-1]
        assert origin.istatus == NO_EXIT
        assert origin.ilay == 2
        assert np.isclose(origin.x, delr)
        assert np.isclose(origin.y, 0.3)
        # from the dry column to the last wet cell of layer 2
        drop = back[back.ireason == DROPPED]
        assert len(drop) == 1
        assert drop.iloc[0].icell == ncol + jdry
        assert np.isclose(drop.iloc[0].x, xdry)
        assert botm[1] < drop.iloc[0].z < heads[1, jdry - 1]

    origin = backs[2].iloc[-1]
    assert origin.istatus == BOUNDARY
    assert origin.ilay == 3
    assert jrch * delr < origin.x < (jrch + 1) * delr
    assert origin.ireason == TERMINATE
    assert (backs[2].ireason == WEAKSINK).sum() == 1

    # forward from the first origin
    origin = backs[0].iloc[-1]
    travel = origin.trelease - origin.t
    (again,) = track(test, "again", [(1, origin.x, origin.y, origin.z)], travel)
    cols = ["x", "y", "z"]
    assert np.allclose(
        again.iloc[-1][cols].astype(float), end[cols].astype(float), atol=1e-3
    )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_gwf_sim(t.name, t.workspace / "gwf", t.targets["mf6"]),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
    )
    test.run()
