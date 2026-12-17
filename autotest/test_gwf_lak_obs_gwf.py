"""
Test that LAK "lak" observations report the lake-aquifer flow that the
budget uses, including when the lake stage is below a connection's bottom.

The observation recomputed the flow from the stored hcof as
hcof * (stage - head), but the budget flow for a connection whose
aquifer head is above the connection bottom is cond * (max(stage, belev) -
head). When the stage was below the connection bottom and the aquifer head
was above it, as for the side connections of a dry or nearly dry lake, the
observation overstated the flow from the aquifer to the lake, so a lake
balance assembled from the observations did not close, while the
listing-file budget did.

Three setups are run with the default and the IMPLICIT formulations:

- column: a steady-state lake with horizontal connections to a layer-1
  cell (bottom 10) and a layer-2 cell. Distant constant heads keep the
  aquifer heads near 15, and a withdrawal draws the stage down to about 5,
  below the layer-1 connection bottom.
- fill: a dry lake whose basin occupies the central cells of layers 1 and
  2, with the water table above the lake bottom. The lake fills from
  seepage through its sides, so for many time steps the stage is below the
  bottom of the layer-1 side connections while the aquifer head is above it.
- runoff: the same dry lake with runoff into it. The lake bottom is leaky
  and the sides are tight, and layer 3 drains to a low head, so runoff
  leaks out through the bottom, the lake stays nearly dry, and the sides
  seep into the lake above the stage.

The basin models use the Newton formulation, which computes the conductance
of a horizontal connection from the higher of the stage and the head. With
the standard formulation the average of the two is used, which is below
the bottom of the layer-1 side connections while the lake is low, so those
connections carry no flow and the bug does not show.

For every case and time step, each "lak" observation must equal the
connection's LAK flow in the GWF budget file and the flow from the
connection conductance with the stage clamped to the connection bottom, and
the lake balance assembled from the observations alone must close.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

setups = ["column", "fill", "runoff"]
cases = [f"lakobs-{s}{suffix}" for s in setups for suffix in ("", "-imp")]


def parse(name):
    setup = name.split("-")[1]
    return setup, name.endswith("-imp")


def add_ims(sim, newton):
    flopy.mf6.ModflowIms(
        sim,
        complexity="simple",
        outer_maximum=500,
        inner_maximum=200,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        rcloserecord=[1e-6, "strict"],
        linear_acceleration="bicgstab",
        under_relaxation="dbd" if newton else None,
    )


# column: 2 layers, 1 row, the lake in column 1 (both layers inactive)
column_botm = [10.0, 0.0]
# basin: 3 layers, 9 x 9 cells; the lake occupies the central 3 x 3 cells of
# layers 1 and 2, so its bottom is the top of layer 3 (10) and its sides are
# layer 1 (bottom 20) and layer 2 (bottom 10)
basin_botm = [20.0, 10.0, 0.0]
basin = range(3, 6)


def get_connections(setup):
    """Return (cellid, type, bottom elevation) for each lake connection."""
    if setup == "column":
        return [((k, 0, 1), "horizontal", column_botm[k]) for k in range(2)]
    connections = [((2, i, j), "vertical", basin_botm[1]) for i in basin for j in basin]
    for k in (0, 1):
        for i in basin:
            for j in basin:
                for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    ii, jj = i + di, j + dj
                    if ii not in basin or jj not in basin:
                        connections.append(((k, ii, jj), "horizontal", basin_botm[k]))
    return connections


def build_column(sim):
    # steady state, with a withdrawal drawing the stage below the layer-1
    # connection bottom
    flopy.mf6.ModflowTdis(sim)
    add_ims(sim, newton=False)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    nlay, ncol = 2, 5
    idomain = np.ones((nlay, 1, ncol), dtype=int)
    idomain[:, :, 0] = 0
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=1,
        ncol=ncol,
        delr=100.0,
        delc=100.0,
        top=20.0,
        botm=column_botm,
        idomain=idomain,
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(k, 0, ncol - 1), 15.0] for k in range(nlay)]
    )
    perioddata = [[0, "withdrawal", 125.0]]
    return gwf, 8.0, {"horizontal": 0.01}, 100.0, perioddata


def build_basin(sim, setup):
    # transient; the lake starts dry (the initial stage is the lake bottom)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(200.0, 10, 1.2)])
    add_ims(sim, newton=True)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton")
    nlay, nrow, ncol = 3, 9, 9
    idomain = np.ones((nlay, nrow, ncol), dtype=int)
    for k in (0, 1):
        for i in basin:
            for j in basin:
                idomain[k, i, j] = 0
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=50.0,
        delc=50.0,
        top=30.0,
        botm=basin_botm,
        idomain=idomain,
    )
    if setup == "fill":
        # water table at 25 everywhere; the lake fills from its sides
        h0 = [25.0, 25.0, 25.0]
        k33 = [1.0, 1.0, 1.0]
        bedleak = {"vertical": 0.1, "horizontal": 0.1}
        perioddata = []
    else:
        # water table at 25 in layers 1 and 2, but layer 3 below the lake
        # drains to 5 and a low vertical conductivity in layers 1 and 2 keeps
        # them wet. The bottom is leaky and the sides are tight, so the lake
        # stays nearly dry: runoff leaks out through the bottom while the
        # sides seep into the lake above the stage
        h0 = [25.0, 25.0, 5.0]
        k33 = [0.01, 0.01, 5.0]
        bedleak = {"vertical": 1.0, "horizontal": 0.005}
        perioddata = [[0, "runoff", 500.0]]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=5.0, k33=k33)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=0.1, ss=1e-5, transient={0: True})
    strt = np.array(h0)[:, None, None] * np.ones((nlay, nrow, ncol))
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    chd = [
        [(k, i, j), h0[k]]
        for k in range(nlay)
        if basin_botm[k] < h0[k]
        for i in range(nrow)
        for j in range(ncol)
        if i in (0, nrow - 1) or j in (0, ncol - 1)
    ]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    return gwf, basin_botm[1], bedleak, 50.0, perioddata


def build_models(idx, test):
    name = cases[idx]
    setup, implicit = parse(name)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    if setup == "column":
        gwf, strt, bedleak, width, perioddata = build_column(sim)
    else:
        gwf, strt, bedleak, width, perioddata = build_basin(sim, setup)
    connections = get_connections(setup)

    connectiondata = []
    obs = [
        ("stage", "stage", 1),
        ("runoff", "runoff", 1),
        ("wdl", "withdrawal", 1),
        ("sto", "storage", 1),
    ]
    for iconn, (cellid, ctype, _) in enumerate(connections):
        connectiondata.append(
            [0, iconn, cellid, ctype, bedleak[ctype], 0.0, 0.0, width, width]
        )
        obs += [
            (f"q{iconn + 1}", "lak", 1, iconn + 1),
            (f"c{iconn + 1}", "conductance", 1, iconn + 1),
        ]
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        nlakes=1,
        save_flows=True,
        packagedata=[[0, strt, len(connections)]],
        connectiondata=connectiondata,
        perioddata={0: perioddata},
    )
    if implicit:
        lak.implicit = True
    lak.obs.initialize(
        filename=f"{name}.lak.obs", continuous={(f"{name}.lak.bsv", "binary"): obs}
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("head", "all"), ("budget", "all")],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    setup, _ = parse(name)
    ws = test.workspace
    connections = get_connections(setup)
    obs = flopy.utils.Mf6Obs(ws / f"{name}.lak.bsv", isBinary=True).get_data()
    lakflows = flopy.utils.CellBudgetFile(ws / f"{name}.cbc").get_data(text="LAK")
    heads = flopy.utils.HeadFile(ws / f"{name}.hds")
    qcols = [f"Q{i + 1}" for i in range(len(connections))]
    assert len(lakflows) == len(obs)

    nseep = 0
    for v, rec in zip(obs, lakflows):
        h = heads.get_data(totim=v["totim"])
        stage = v["STAGE"]

        # each observed flow (positive into the aquifer) must be the flow the
        # GWF budget reports for that connection
        q = np.array([v[c] for c in qcols])
        assert np.allclose(q, rec["q"], rtol=1e-6, atol=1e-8), (
            f"{name} time {v['totim']}: lak obs {q} != budget {rec['q']}"
        )

        # the lake balance assembled from the observations must close
        lake_in = v["RUNOFF"] + v["WDL"] + v["STO"]
        residual = lake_in - q.sum()
        scale = max(abs(v["RUNOFF"]), abs(v["WDL"]), np.abs(q).sum(), 1.0)
        assert abs(residual) < 1e-5 * scale, (
            f"{name} time {v['totim']}: lake balance from obs does not close: "
            f"inflow terms {lake_in}, lak obs sum {q.sum()}, residual {residual}"
        )

        # count connections with a seepage face: the stage below the
        # connection bottom while the aquifer head is above it (the case the
        # observation got wrong)
        for cellid, _, belev in connections:
            nseep += int(stage < belev < h[cellid])

        # each observed flow must be the flow from the connection
        # conductance, with the stage clamped to the connection bottom
        for iconn, (cellid, _, belev) in enumerate(connections):
            hh = max(h[cellid], belev)
            expected = v[f"C{iconn + 1}"] * (max(stage, belev) - hh)
            assert np.isclose(q[iconn], expected, rtol=1e-6, atol=1e-8), (
                f"{name} time {v['totim']} connection {iconn + 1}: "
                f"lak obs {q[iconn]} != {expected}"
            )

    # every setup must exercise the seepage-face case
    assert nseep > 0, f"{name}: no connection had a seepage face"


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
    )
    test.run()
