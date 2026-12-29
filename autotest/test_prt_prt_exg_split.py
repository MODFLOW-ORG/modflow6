"""
Test that splitting a model in two at a PRT-PRT exchange does not
change particle tracks.

A grid of two layers with varying hydraulic conductivity is simulated
whole, and as a left and a right model joined by GWF-GWF and PRT-PRT
exchanges. Flow is from west to east. The top layer is unconfined.
Pumping wells on both sides of the interface bend the flow, so
particles cross the interface in both directions.

Particles are released in every cell. Each particle must have one
termination record over both split models, and the same track as in
the whole model, in world coordinates, to within solver tolerance.

The models use a DIS grid, a DISV grid, or a DIS grid with the right
model turned 180 degrees.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework

simname = "prtsplit"
cases = [f"{simname}dis", f"{simname}disv", f"{simname}rot"]

nlay, nrow, ncol = 2, 10, 12
nleft = ncol // 2
top, botm = 10.0, [5.0, 0.0]
porosity = 0.1
hwest, heast = 9.0, 7.0
rng = np.random.default_rng(0)
hk = 10.0 ** rng.uniform(-0.5, 0.5, (nlay, nrow, ncol))
# layer, row and column in the whole grid, and rate
wells = [((1, 2, nleft - 1), -15.0), ((1, 7, nleft + 1), -5.0)]
# offset of release points from the cell center
offset = rng.uniform(-0.4, 0.4, (nlay, nrow, ncol, 3))


def build_models(idx, test):
    name = cases[idx]
    disv = "disv" in name

    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, perioddata=[(1000.0, 1, 1.0)])

    def add_models(suffix, cols, rotated=False):
        """Add flow and tracking models of some columns of the whole grid"""

        def cell(k, i, j):
            """Get the cell ID in this model of a cell of the whole grid"""
            j -= cols[0]
            if rotated:
                i, j = nrow - 1 - i, len(cols) - 1 - j
            return (k, i * len(cols) + j) if disv else (k, i, j)

        def face(side):
            """Get the IFLOWFACE number of the west or east side"""
            if rotated:
                side = {"west": "east", "east": "west"}[side]
            return (
                {"west": 4, "east": 2}[side] if disv else {"west": 1, "east": 3}[side]
            )

        origin = {"xorigin": float(cols[0])}
        if rotated:
            origin = {"xorigin": cols[-1] + 1.0, "yorigin": float(nrow), "angrot": 180}
        if disv:
            kwargs = get_disv_kwargs(nlay, nrow, len(cols), 1.0, 1.0, top, botm)
        else:
            kwargs = {
                "nlay": nlay,
                "nrow": nrow,
                "ncol": len(cols),
                "delr": 1.0,
                "delc": 1.0,
                "top": top,
                "botm": botm,
            }
        kwargs.update(origin)
        k = hk[:, :, cols]
        if rotated:
            k = k[:, ::-1, ::-1]

        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{suffix}")
        dis = flopy.mf6.ModflowGwfdisv if disv else flopy.mf6.ModflowGwfdis
        dis(gwf, **kwargs)
        flopy.mf6.ModflowGwfic(gwf, strt=hwest)
        flopy.mf6.ModflowGwfnpf(
            gwf, icelltype=[1, 0], k=k.reshape(nlay, -1) if disv else k, k33=0.1
        )
        chd = [
            [cell(k, i, j), head, face(side)]
            for j, head, side in [(0, hwest, "west"), (ncol - 1, heast, "east")]
            if j in cols
            for k in range(nlay)
            for i in range(nrow)
        ]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["IFLOWFACE"])
        flopy.mf6.ModflowGwfwel(
            gwf,
            stress_period_data=[[cell(*c), q] for c, q in wells if c[2] in cols],
        )

        prt = flopy.mf6.ModflowPrt(sim, modelname=f"prt{suffix}")
        dis = flopy.mf6.ModflowPrtdisv if disv else flopy.mf6.ModflowPrtdis
        dis(prt, **kwargs)
        flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
        points = []
        for k, i, j in np.ndindex(nlay, nrow, ncol):
            if j not in cols:
                continue
            dx, dy, dz = offset[k, i, j]
            x, y = j + 0.5 + dx - cols[0], nrow - i - 0.5 + dy
            if rotated:
                x, y = len(cols) - x, nrow - y
            z = [6.0, 2.5][k] + dz
            points.append((len(points), cell(k, i, j), x, y, z, f"P{k}_{i}_{j}"))
        flopy.mf6.ModflowPrtprp(
            prt,
            boundnames=True,
            nreleasepts=len(points),
            packagedata=points,
            perioddata={0: ["FIRST"]},
            exit_solve_tolerance=1e-10,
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
        return gwf, prt, cell, face

    whole = add_models("w", range(ncol))
    left = add_models("l", range(nleft))
    right = add_models("r", range(nleft, ncol), rotated="rot" in name)

    gwfl, prtl, cell1, face1 = left
    gwfr, prtr, cell2, face2 = right
    joined = [
        (cell1(k, i, nleft - 1), cell2(k, i, nleft))
        for k in range(nlay)
        for i in range(nrow)
    ]
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        nexg=len(joined),
        exgmnamea=gwfl.name,
        exgmnameb=gwfr.name,
        exchangedata=[(c1, c2, 1, 0.5, 0.5, 1.0) for c1, c2 in joined],
        filename=f"{name}.gwfgwf",
    )
    flopy.mf6.ModflowPrtprt(
        sim,
        exgtype="PRT6-PRT6",
        nexg=len(joined),
        exgmnamea=prtl.name,
        exgmnameb=prtr.name,
        gwfmodelname1=gwfl.name,
        gwfmodelname2=gwfr.name,
        auxiliary=["IFLOWFACE1", "IFLOWFACE2"],
        exchangedata=[(c1, c2, face1("east"), face2("west")) for c1, c2 in joined],
        filename=f"{name}.prtprt",
    )

    for i, models in enumerate([[whole], [left, right]]):
        ims = flopy.mf6.ModflowIms(
            sim,
            pname=f"ims{i}",
            filename=f"{name}{i}.ims",
            outer_dvclose=1e-10,
            outer_maximum=200,
            inner_dvclose=1e-11,
            inner_maximum=200,
            rcloserecord=1e-9,
            linear_acceleration="bicgstab",
        )
        sim.register_solution_package(ims, [m[0].name for m in models])
    for i, models in enumerate([[whole], [left, right]]):
        ems = flopy.mf6.ModflowEms(sim, pname=f"ems{i}", filename=f"{name}{i}.ems")
        sim.register_solution_package(ems, [m[1].name for m in models])
    return sim


def load_tracks(ws, suffix, xorigin=0.0, rotated=False):
    """Load a model's tracks and convert them to world coordinates"""
    trk = pd.read_csv(ws / f"prt{suffix}.trk.csv")
    if rotated:
        trk["x"], trk["y"] = ncol - trk["x"], nrow - trk["y"]
    else:
        trk["x"] += xorigin
    trk["model"] = suffix
    return trk


def check_output(idx, test):
    ws = Path(test.workspace)
    whole = load_tracks(ws, "w")
    split = pd.concat(
        [load_tracks(ws, "l"), load_tracks(ws, "r", nleft, "rot" in cases[idx])]
    )

    # one release and one termination per particle over both models
    names = {f"P{k}_{i}_{j}" for k, i, j in np.ndindex(nlay, nrow, ncol)}
    for trk in (whole, split):
        for ireason in (0, 3):
            assert sorted(trk[trk.ireason == ireason].name) == sorted(names)

    # particles cross in both directions
    first = split[split.ireason == 0].set_index("name").model
    last = split[split.ireason == 3].set_index("name").model
    for way in (("l", "r"), ("r", "l")):
        assert ((first == way[0]) & (last.reindex(first.index) == way[1])).sum() > 5

    # same tracks. a termination comes after a cell exit at the same time
    by = ["name", "t", "ireason"]
    whole = whole.sort_values(by, kind="stable").reset_index(drop=True)
    split = split.sort_values(by, kind="stable").reset_index(drop=True)
    assert len(whole) == len(split)
    for col in ("name", "ireason", "istatus", "ilay"):
        assert (whole[col] == split[col]).all(), col
    for col in ("x", "y", "z", "t"):
        assert np.allclose(whole[col], split[col], rtol=1e-6, atol=1e-6), col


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
