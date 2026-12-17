"""
Track particles forward, then backward from where they end. Each should
follow its path in reverse, and return to where it started.

Flow is confined, through three layers, with recharge at the top and a
well in the bottom layer, which some of the particles pass. In the
transient cases the first stress period is steady, the gradient changes
in the second and reverses in the third, and the aquifer stores and
releases water. The periods differ in length, and their time steps vary.
The backward run takes two steps in a period where the flow model takes
one, so it uses some flows twice.

In one case the backward run reads a flow model with a shorter steady
period, and extended tracking makes up the difference.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.discretization import StructuredGrid, VertexGrid
from flopy.utils.cvfdutil import get_disv_gridprops, gridlist_to_verts
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "bkr"

nlay, nrow, ncol = 3, 10, 10
delr = 10.0
length = delr * ncol
top, botm = 30.0, [20.0, 10.0, 0.0]
porosity = 0.1
REASON_RELEASE, REASON_TIMESTEP, REASON_TERMINATE = 0, 2, 3
TERM_TIMEOUT = 10

steady = [(300.0, 3, 1.2)]
transient = [(200.0, 1, 1.0), (100.0, 4, 1.5), (60.0, 3, 1.3)]
shorter = [(120.0, 1, 1.0), *transient[1:]]
left_heads = [0.3, 1.0, -1.0]

# name: (grid, forward periods, backward periods)
cases = {
    "dis_ss": ("dis", steady, steady),
    "dis_tr": ("dis", transient, transient),
    "dis_ext": ("dis", transient, shorter),
    "quad_ss": ("quad", steady, steady),
    "quad_tr": ("quad", transient, transient),
    "hex_ss": ("hex", steady, steady),
    "hex_tr": ("hex", transient, transient),
}

# x, y, z
release_points = [
    (23.0, 34.0, 27.0),
    (37.0, 52.0, 14.0),
    (41.0, 56.0, 4.0),
    (48.0, 71.0, 8.0),
    (45.0, 43.0, 22.0),
    (33.0, 47.0, 3.0),
]
well_point = (54.0, 56.0)


def hexagon_kwargs():
    """Regular hexagons in offset rows, covering about the same area."""
    radius = delr / np.sqrt(3.0)
    angles = np.radians(90 - 60 * np.arange(6))
    index, vertices, cell2d = {}, [], []
    for ic, (i, j) in enumerate(np.ndindex(11, 10)):
        xc = delr * (j + 0.5 + 0.5 * (i % 2))
        yc = length - 1.5 * radius * i - 5.0
        ivs = []
        for x, y in zip(xc + radius * np.cos(angles), yc + radius * np.sin(angles)):
            key = (round(x, 6), round(y, 6))
            if key not in index:
                index[key] = len(vertices)
                vertices.append([len(vertices), x, y])
            ivs.append(index[key])
        cell2d.append([ic, xc, yc, len(ivs), *ivs])
    return {
        "nlay": nlay,
        "ncpl": len(cell2d),
        "nvert": len(vertices),
        "top": top,
        "botm": botm,
        "vertices": vertices,
        "cell2d": cell2d,
    }


def quad_kwargs():
    """Square cells, with a patch in the middle refined two to one."""
    idomain = np.ones((1, nrow, ncol), dtype=int)
    idomain[0, 4:7, 3:6] = 0
    coarse = StructuredGrid(
        delc=np.full(nrow, delr), delr=np.full(ncol, delr), idomain=idomain
    )
    fine = StructuredGrid(
        delc=np.full(6, delr / 2),
        delr=np.full(6, delr / 2),
        idomain=np.ones((1, 6, 6), dtype=int),
        xoff=3 * delr,
        yoff=3 * delr,
    )
    props = get_disv_gridprops(*gridlist_to_verts([coarse, fine]))
    return {"nlay": nlay, "top": top, "botm": botm, **props}


def get_grid(grid):
    """
    Get the discretization's arguments, the centers of the cells in a
    layer, and a function to find the cell in a layer containing a point.
    """
    if grid == "dis":
        kwargs = {
            "nlay": nlay,
            "nrow": nrow,
            "ncol": ncol,
            "delr": delr,
            "delc": delr,
            "top": top,
            "botm": botm,
        }
        centers = [
            (delr * (j + 0.5), length - delr * (i + 0.5))
            for i, j in np.ndindex(nrow, ncol)
        ]

        def locate(x, y):
            return int((length - y) // delr) * ncol + int(x // delr)
    else:
        kwargs = hexagon_kwargs() if grid == "hex" else quad_kwargs()
        centers = [(c[1], c[2]) for c in kwargs["cell2d"]]
        locate = VertexGrid(kwargs["vertices"], kwargs["cell2d"]).intersect
    return kwargs, np.array(centers), locate


def get_cellid(grid, k, icell2d):
    return (k, *divmod(icell2d, ncol)) if grid == "dis" else (k, icell2d)


def build_gwf_sim(
    name, ws, mf6, grid, periods, well_rate=-0.5, recharge=0.001, water_table=None
):
    """
    Flow is confined unless a water table elevation is given, to which
    constant heads are relative. Then the top layer is unconfined.
    """
    datum = water_table or 0.0
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=periods)
    flopy.mf6.ModflowIms(
        sim, linear_acceleration="BICGSTAB", outer_dvclose=1e-9, inner_dvclose=1e-10
    )
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    kwargs, centers, locate = get_grid(grid)
    dis = flopy.mf6.ModflowGwfdis if grid == "dis" else flopy.mf6.ModflowGwfdisv
    dis(gwf, **kwargs)
    flopy.mf6.ModflowGwfic(gwf, strt=datum)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=[int(water_table is not None), 0, 0],
        k=2.0,
        k33=0.2,
        save_specific_discharge=True,
        save_saturation=True,
    )
    if len(periods) > 1:
        # large enough for the heads to change throughout each period
        flopy.mf6.ModflowGwfsto(
            gwf,
            iconvert=[int(water_table is not None), 0, 0],
            ss=1e-2,
            sy=0.1,
            steady_state={0: True},
            transient={1: True},
        )
    ids = range(len(centers))
    left = [i for i in ids if centers[i, 0] < delr + 0.1]
    right = [i for i in ids if centers[i, 0] > length - delr]
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            kper: [
                *[
                    [get_cellid(grid, k, i), datum + h]
                    for k in range(nlay)
                    for i in left
                ],
                *[[get_cellid(grid, k, i), datum] for k in range(nlay) for i in right],
            ]
            for kper, h in enumerate(left_heads[: len(periods)])
        },
    )
    flopy.mf6.ModflowGwfrch(
        gwf,
        auxiliary=["IFLOWFACE"],
        stress_period_data=[[get_cellid(grid, 0, i), recharge, -1] for i in ids],
    )
    well = get_cellid(grid, nlay - 1, locate(*well_point))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[well, well_rate]])
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(
    name, gwf_ws, ws, mf6, grid, periods, points, stoptime, backward=False, **kwargs
):
    """
    Points are a list of (k, icell2d, x, y, z). Any other arguments are
    options for the release point package.
    """
    if backward:
        periods = [(perlen, max(nstp, 2), mult) for perlen, nstp, mult in periods]
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, backward=backward, nper=len(periods), perioddata=periods)
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    dis = flopy.mf6.ModflowPrtdis if grid == "dis" else flopy.mf6.ModflowPrtdisv
    dis(prt, **get_grid(grid)[0])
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
            [n, get_cellid(grid, k, i), x, y, z]
            for n, (k, i, x, y, z) in enumerate(points)
        ],
        nreleasetimes=1,
        releasetimes=[(sum(perlen for perlen, *_ in periods) if backward else 0.0,)],
        exit_solve_tolerance=1e-10,
        extend_tracking=True,
        stoptime=stoptime,
        **kwargs,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    grid, fwd_periods, bwd_periods = cases[case]
    mf6 = test.targets["mf6"]
    _, centers, locate = get_grid(grid)
    points = [
        (int((top - z) // 10.0), locate(x, y), x, y, z) for x, y, z in release_points
    ]
    total = sum(perlen for perlen, *_ in fwd_periods)
    fwd_ws = test.workspace / "gwf"
    sims = [
        build_gwf_sim(test.name, fwd_ws, mf6, grid, fwd_periods),
        build_prt_sim(
            test.name,
            fwd_ws,
            test.workspace / "fwd",
            mf6,
            grid,
            fwd_periods,
            points,
            total,
        ),
    ]
    if bwd_periods != fwd_periods:
        ws = test.workspace / "gwf_bwd"
        sims.append(build_gwf_sim(test.name, ws, mf6, grid, bwd_periods))
    return sims


def load_tracks(ws, name):
    return pd.read_csv(ws / f"{get_model_name(name, 'prt')}.trk.csv")


def check_output(case, test):
    grid, fwd_periods, bwd_periods = cases[case]
    fwd = load_tracks(test.workspace / "fwd", test.name)
    total = sum(perlen for perlen, *_ in fwd_periods)
    ends = fwd.groupby("irpt").last()
    assert len(ends) == len(release_points)
    assert (ends.istatus == TERM_TIMEOUT).all(), ends
    assert np.allclose(ends.t, total)

    # some of the particles pass the well
    _, centers, locate = get_grid(grid)
    well = (nlay - 1) * len(centers) + locate(*well_point) + 1
    assert well in fwd.icell.to_numpy()

    gwf_ws = test.workspace / ("gwf" if fwd_periods == bwd_periods else "gwf_bwd")
    # the backward run's flow model ends when the forward one does
    offset = total - sum(perlen for perlen, *_ in bwd_periods)
    points = [
        (int(p.ilay) - 1, int(p.icell - 1) % len(centers), p.x, p.y, p.z)
        for p in ends.itertuples()
    ]
    sim = build_prt_sim(
        test.name,
        gwf_ws,
        test.workspace / "bwd",
        test.targets["mf6"],
        grid,
        bwd_periods,
        points,
        -offset,
        backward=True,
    )
    sim.write_simulation(silent=True)
    success, buff = sim.run_simulation(silent=True, report=True)
    assert success, "\n".join(buff)

    # compare positions at the start, and at the ends of the time steps
    bwd = load_tracks(test.workspace / "bwd", test.name)
    bwd["t"] = bwd.t + offset
    fwd, bwd = (
        df[df.ireason.isin([REASON_RELEASE, REASON_TIMESTEP, REASON_TERMINATE])]
        .drop_duplicates(["irpt", "t"])
        .sort_values("t")
        for df in (fwd, bwd)
    )
    both = pd.merge_asof(
        fwd,
        bwd,
        on="t",
        by="irpt",
        suffixes=("_fwd", "_bwd"),
        tolerance=1e-5,
        direction="nearest",
    )
    nstp = sum(nstp for _, nstp, _ in fwd_periods)
    assert len(both) == (nstp + 1) * len(release_points)
    for c in ["x", "y", "z"]:
        diff = np.abs(both[f"{c}_fwd"] - both[f"{c}_bwd"])
        assert diff.max() < 1e-5, (c, diff.max())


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
