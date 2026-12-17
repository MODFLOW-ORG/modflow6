"""
Track particles backward, then forward from where and when each backward
track ends. Each should return to where it started.

The flow models are those of the retrace test. In some cases the layers
are uneven, hydraulic conductivity varies, and the middle layer has
inactive and pass-through cells. In others the top layer has a water
table, which moves from step to step.

Where the water table rises between time steps, it leaves a gap which no
forward path reaches. A backward track that enters the gap ends there, at
the start of the step, below the water table. These tracks can't be
expected to return, so they are only counted.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils import HeadFile
from framework import TestFramework
from prt_test_utils import get_model_name
from test_prt_backward_retrace import (
    botm,
    build_gwf_sim,
    build_prt_sim,
    delr,
    get_cellid,
    get_grid,
    length,
    load_tracks,
    ncol,
    nlay,
    nrow,
    top,
    transient,
    well_point,
)

simname = "bkb"

total = sum(perlen for perlen, *_ in transient)
npoints = 60
TERM_BOUNDARY = 2

# name: (grid, uneven layers, water table elevation)
cases = {
    "unev": ("dis", True, None),
    "unev_wt": ("dis", True, 27.0),
    "quad_wt": ("quad", False, 27.0),
    "hex_wt": ("hex", False, 27.0),
}


def get_layers():
    """Layer bottoms and idomain for the cases with uneven layers."""
    rng = np.random.default_rng(0)
    bottoms = np.array(botm)[:, None, None] * np.ones((nlay, nrow, ncol))
    bottoms[:2] += rng.uniform(-2.0, 2.0, (2, nrow, ncol))
    idomain = np.ones((nlay, nrow, ncol), dtype=int)
    # spaced so that none share a face. If surrounded by them, a cell can
    # take in water through every face, where a forward particle stops
    idomain[1, 1:8:3, 1:8:3] = -1
    idomain[1, 3:8:3, 3:8:3] = 0
    # pass-through cells have no thickness
    bottoms[1] = np.where(idomain[1] == -1, bottoms[0], bottoms[1])
    return bottoms, idomain


def set_layers(model):
    bottoms, idomain = get_layers()
    model.dis.botm = bottoms
    model.dis.idomain = idomain


def get_points(grid, uneven, heads):
    """
    Points in random cells, as (k, icell2d, x, y, z). Not in the well or
    constant-head cells, where a forward particle stops when it enters.
    """
    rng = np.random.default_rng(1)
    _, centers, locate = get_grid(grid)
    heads = heads.reshape(nlay, -1)
    ncpl = len(centers)
    bottoms = np.array(botm)[:, None] * np.ones((nlay, ncpl))
    idomain = np.ones((nlay, ncpl), dtype=int)
    if uneven:
        bottoms, idomain = (a.reshape(nlay, ncpl) for a in get_layers())
    tops = np.vstack([np.full(ncpl, top), bottoms[:-1]])
    tops[0] = np.minimum(tops[0], heads[0]) if heads[0].max() > botm[0] else tops[0]
    active = [
        (k, i)
        for k, i in np.ndindex(nlay, ncpl)
        if idomain[k, i] == 1
        and delr + 0.1 < centers[i, 0] < length - delr
        and (k, i) != (nlay - 1, locate(*well_point))
    ]
    points = []
    for n in rng.choice(len(active), npoints, replace=False):
        k, i = active[n]
        x, y = centers[i] + rng.uniform(-1.5, 1.5, 2)
        z = bottoms[k, i] + rng.uniform(0.1, 0.9) * (tops[k, i] - bottoms[k, i])
        points.append((k, i, x, y, z))
    return points


def build_models(case, test):
    grid, uneven, water_table = cases[case]
    sim = build_gwf_sim(
        test.name,
        test.workspace / "gwf",
        test.targets["mf6"],
        grid,
        transient,
        recharge=0.002,
        water_table=water_table,
    )
    if uneven:
        gwf = sim.get_model()
        set_layers(gwf)
        rng = np.random.default_rng(2)
        k = 2.0 * np.exp(rng.normal(0.0, 0.7, (nlay, nrow, ncol)))
        gwf.npf.k = k
        gwf.npf.k33 = 0.1 * k
    return [sim]


def track(case, test, points, times=None):
    """Track backward, or forward if given release times."""
    grid, uneven, _ = cases[case]
    ws = test.workspace / ("bwd" if times is None else "fwd")
    sim = build_prt_sim(
        test.name,
        test.workspace / "gwf",
        ws,
        test.targets["mf6"],
        grid,
        transient,
        points,
        0.0 if times is None else total,
        backward=times is None,
    )
    prt = sim.get_model()
    if uneven:
        set_layers(prt)
    if times is not None:
        # a package for each particle, as release times differ
        prt.remove_package("prp")
        for n, (k, i, x, y, z) in enumerate(points):
            flopy.mf6.ModflowPrtprp(
                prt,
                pname=f"prp{n}",
                filename=f"{prt.name}.prp{n}",
                nreleasepts=1,
                packagedata=[[0, get_cellid(grid, k, i), x, y, z]],
                nreleasetimes=1,
                releasetimes=[(times[n],)],
                exit_solve_tolerance=1e-10,
            )
    sim.write_simulation(silent=True)
    success, buff = sim.run_simulation(silent=True, report=True)
    assert success, "\n".join(buff)
    return load_tracks(ws, test.name)


def check_output(case, test):
    grid, uneven, water_table = cases[case]
    gwf_name = get_model_name(test.name, "gwf")
    hds = HeadFile(test.workspace / "gwf" / f"{gwf_name}.hds")
    heads = {t: hds.get_data(totim=t).reshape(nlay, -1) for t in hds.get_times()}
    points = get_points(grid, uneven, heads[hds.get_times()[-1]])
    ncpl = len(get_grid(grid)[1])

    bwd = track(case, test, points).groupby("irpt").last()
    assert len(bwd) == npoints
    ends = [
        (int(p.ilay) - 1, int(p.icell - 1) % ncpl, p.x, p.y, p.z)
        for p in bwd.itertuples()
    ]
    times = np.maximum(bwd.t.to_numpy(), 0.0)
    fwd = track(case, test, ends, times).groupby("iprp").last()
    assert len(fwd) == npoints

    # tracks that end at recharge between steps, rather than at the water table
    steps = np.array(hds.get_times()[:-1])
    gap = (bwd.istatus == TERM_BOUNDARY).to_numpy() & np.array(
        [np.isclose(t, steps, atol=1e-6).any() for t in times]
    )
    assert gap.sum() <= (0 if water_table is None else 0.1 * npoints), gap.sum()

    # some tracks end at the water table, or the top if confined
    assert ((bwd.istatus == TERM_BOUNDARY) & ~gap).sum() >= 5

    start = pd.DataFrame(points, columns=["k", "i", "x", "y", "z"])
    for c in ["x", "y", "z"]:
        diff = np.abs(fwd[c].to_numpy() - start[c].to_numpy())[~gap]
        assert diff.max() < 1e-5, (c, diff.max())
    assert np.allclose(fwd.t[~gap], total)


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
