"""
Compare backward tracks with MODPATH 7's.

The flow models are those of the retrace test, with a longer steady
period and a well that injects. One particle is released in each cell at
the end of the simulation. Some go back to where their water entered, at
the top or in a constant-head cell. Some are still moving at the start of
the simulation, and some stop at the well if told to stop at weak
sources. Each should end in the same place, at the same time, with the
same status.

In the cases with a water table, particles start below the top layer, and
there is enough recharge for some to come back up to the water table.
MODPATH 7 moves particles up and down with the water table, in proportion
to the saturated thickness. PRT keeps their elevation. So only status is
compared for particles in the top layer while the water table moves.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name
from test_prt_backward_retrace import (
    botm,
    build_gwf_sim,
    build_prt_sim,
    delr,
    get_grid,
    nlay,
    porosity,
)

simname = "bm"

transient = [(800.0, 1, 1.0), (100.0, 4, 1.5), (60.0, 3, 1.3)]
steady = [(960.0, 1, 1.0)]

TERM_BOUNDARY, TERM_WEAK_SOURCE, TERM_NO_EXITS, TERM_TIMEOUT = 2, 4, 5, 10

# MODPATH 7 reports status 1, active, for particles still moving at the end
STATUSES = {1: TERM_TIMEOUT}

# offset from a cell's lower left corner, as a fraction of its size
localx, localy, localz = 0.4, 0.3, 0.7

# name: (grid, stop at weak sources, water table elevation, periods)
cases = {
    "dis_pass": ("dis", False, None, transient),
    "dis_stop": ("dis", True, None, transient),
    "quad_pass": ("quad", False, None, transient),
    "quad_stop": ("quad", True, None, transient),
    "wt_ss": ("dis", False, 27.0, steady),
    "wt_tr": ("dis", False, 27.0, transient),
}


def get_points(grid, water_table):
    """Release points as (k, icell2d, x, y, z)."""
    layers = range(nlay) if water_table is None else range(1, nlay)
    kwargs, centers, locate = get_grid(grid)
    points = []
    for i, (xc, yc) in enumerate(centers):
        size = delr
        if grid == "quad":
            xs = [kwargs["vertices"][iv][1] for iv in kwargs["cell2d"][i][4:]]
            size = max(xs) - min(xs)
        x, y = xc + (localx - 0.5) * size, yc + (localy - 0.5) * size
        points.extend((k, i, x, y, botm[k] + 10.0 * localz) for k in layers)
    return points


def build_mp7_sim(name, ws, mp7, gwf, grid, periods, stop, water_table):
    ncpl = len(get_grid(grid)[1])
    total = sum(perlen for perlen, *_ in periods)
    points = get_points(grid, water_table)
    mp = flopy.modpath.Modpath7(
        modelname=get_model_name(name, "mp7"),
        flowmodel=gwf,
        exe_name=mp7,
        model_ws=ws,
    )
    flopy.modpath.Modpath7Bas(mp, porosity=porosity, defaultiface={"RCH": 6})
    particles = flopy.modpath.ParticleData(
        partlocs=[k * ncpl + i for k, i, *_ in points],
        particleids=range(len(points)),
        structured=False,
        localx=localx,
        localy=localy,
        localz=localz,
        drape=0,
    )
    flopy.modpath.Modpath7Sim(
        mp,
        simulationtype="endpoint",
        trackingdirection="backward",
        weaksinkoption="pass_through",
        weaksourceoption="stop_at" if stop else "pass_through",
        referencetime=total,
        stoptimeoption="specified",
        stoptime=total,
        particlegroups=[
            flopy.modpath.ParticleGroup(
                particledata=particles, filename=f"{name}_mp7.sloc"
            )
        ],
    )
    return mp


def build_models(case, test):
    grid, stop, water_table, periods = cases[case]
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    gwf_sim = build_gwf_sim(
        test.name,
        gwf_ws,
        mf6,
        grid,
        periods,
        well_rate=0.5,
        recharge=0.001 if water_table is None else 0.005,
        water_table=water_table,
    )
    return (
        gwf_sim,
        build_prt_sim(
            test.name,
            gwf_ws,
            test.workspace / "prt",
            mf6,
            grid,
            periods,
            get_points(grid, water_table),
            0.0,
            backward=True,
            stop_at_weak_sink=stop,
        ),
        build_mp7_sim(
            test.name,
            test.workspace / "mp7",
            test.targets["mp7"],
            gwf_sim.get_model(),
            grid,
            periods,
            stop,
            water_table,
        ),
    )


def check_output(case, test):
    grid, stop, water_table, periods = cases[case]
    trk = pd.read_csv(
        test.workspace / "prt" / f"{get_model_name(test.name, 'prt')}.trk.csv"
    )
    prt = trk.groupby("irpt").last()
    mp7 = flopy.utils.EndpointFile(
        test.workspace / "mp7" / f"{get_model_name(test.name, 'mp7')}.mpend"
    ).get_alldata()
    mp7 = pd.DataFrame(mp7).sort_values("particleid").set_index(prt.index)
    assert len(prt) == len(get_points(grid, water_table))
    assert (prt.istatus == mp7.status.replace(STATUSES)).all()

    # MODPATH 7 times count back from the reference time, the end
    total = sum(perlen for perlen, *_ in periods)
    same = pd.Series(True, index=prt.index)
    if water_table is not None:
        # the water table moves in the transient periods
        steady = periods[0][0]
        same[trk[(trk.ilay == 1) & (trk.t > steady + 1e-6)].irpt.unique()] = False
        assert (prt[same].istatus == TERM_BOUNDARY).any()
    assert np.allclose(total - prt.t[same], mp7.time[same], atol=1e-3)
    for c in "xyz":
        assert np.allclose(prt[c][same], mp7[c][same], atol=1e-4), c

    # some of the particles meet the well, which is a weak source
    expected = {TERM_BOUNDARY, TERM_NO_EXITS, TERM_TIMEOUT}
    assert set(prt.istatus) == expected | ({TERM_WEAK_SOURCE} if stop else set())


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
    )
    test.run()
