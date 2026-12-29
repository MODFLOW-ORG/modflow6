"""A chain of three lakes connected by two SILL outlets.

A cross section (1 row, 39 columns, 11 layers of 20 m x 1 m x 10 m cells, top
at 110 m) with three pits that step down to the east. The void of each pit is
inactive (IDOMAIN = 0) and is represented by a lake:

- lake 1 (west), bottom at 50 m, connected to lake 2 by sill 1 (crest 80 m);
- lake 2 (middle), bottom at 40 m, connected to lake 3 by sill 2 (crest 70 m);
- lake 3 (east), bottom at 30 m.

General-head boundaries on both sides hold the regional water table at 25 m,
below every lake bottom, so the lakes are perched and leak to the aquifer.
After a steady-state first period with the lakes inactive, the lakes start
dry and a specified inflow to lake 1 fills the chain: lake 1 spills into
lake 2, lake 2 spills into lake 3, lakes 2 and 3 coalesce, and then all three
coalesce and rise together. The inflow is then turned off: the lakes seep
into the aquifer, separate at the two sills (with some flow back from lake 2
into lake 1 over sill 1), and dry up.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["lak-sill-chain"]

# pit depth, in layers, of each column, and the lake each column belongs to
final = np.array(
    [0, 0,
     1, 2, 3, 4, 5, 6, 6, 6, 5, 4, 3,
     3, 4, 5, 6, 7, 7, 7, 6, 5, 4,
     4, 5, 6, 7, 8, 8, 8, 7, 6, 5, 4, 3, 2, 1,
     0, 0]
)  # fmt: skip
lake_of = np.full(final.size, -1)
lake_of[2:13] = 0
lake_of[13:23] = 1
lake_of[23:37] = 2
nlakes = 3
ncol, nlay = final.size, 11
dx, dy, dz, top = 20.0, 1.0, 10.0, 110.0
hk, vk, ss, sy = 1.0, 0.1, 1.0e-5, 0.15
hghb = 25.0
rain, evap = 0.001, 0.004
qin = 45.0  # inflow to lake 1 while filling
# (lakein, lakeout, crest elevation) of each SILL outlet
sills = [(0, 1, 80.0), (1, 2, 70.0)]
wsill = dy
tconv = 86400.0
# steady state, filling (inflow on), draining (inflow off)
periods = [(1.0, 1, 1.0), (5 * 365.0, 92, 1.0), (7 * 365.0, 64, 1.0)]
budget_frequency = 4

cd, grav = 0.61, 9.80665 * tconv**2


def top_of(k):
    return top - dz * k


def bot_of(k):
    return top - dz * (k + 1)


def sill_flow(h1, h2, zsill):
    """SILL flow from the lakein lake (h1) to the lakeout lake (h2)."""
    hd = np.maximum(h1, h2) - zsill
    q = np.zeros_like(h1)
    on = hd > 0.0
    qw = 2.0 / 3.0 * cd * wsill * np.sqrt(2.0 * grav) * hd[on] ** 1.5
    x = np.minimum(np.abs(h1[on] - h2[on]) / hd[on], 1.0)
    q[on] = np.sign(h1[on] - h2[on]) * qw * x * (2.0 - x)
    return q


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name="mf6", sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(periods), perioddata=periods)
    # the solver settings are explicit and do not rely on a COMPLEXITY option
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-6,
        outer_maximum=200,
        under_relaxation="DBD",
        under_relaxation_theta=0.8,
        under_relaxation_kappa=0.1,
        under_relaxation_gamma=0.0,
        under_relaxation_momentum=0.0,
        backtracking_number=0,
        linear_acceleration="BICGSTAB",
        inner_dvclose=1e-8,
        inner_maximum=300,
        rcloserecord=[1e-6, "strict"],
        relaxation_factor=0.0,
        preconditioner_levels=0,
        preconditioner_drop_tolerance=0.0,
        number_orthogonalizations=0,
    )
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, newtonoptions="NEWTON UNDER_RELAXATION"
    )
    idomain = np.ones((nlay, 1, ncol), dtype=int)
    for j in range(ncol):
        idomain[: final[j], 0, j] = 0
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=1,
        ncol=ncol,
        delr=dx,
        delc=dy,
        top=top,
        botm=[bot_of(k) for k in range(nlay)],
        idomain=idomain,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hghb)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=hk, k33=vk)
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=1, ss=ss, sy=sy, steady_state={0: True}, transient={1: True}
    )
    cond = hk * dz * dy / (dx / 2.0)
    ghb = [
        ((k, 0, j), hghb, cond)
        for k in range(nlay)
        if bot_of(k) < hghb
        for j in (0, ncol - 1)
    ]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: ghb})

    # lake connections: the pit floor below each lake column and the pit walls
    packagedata, connectiondata, tables = [], [], []
    for lak in range(nlakes):
        cols = [j for j in range(ncol) if lake_of[j] == lak]
        conn = [
            [(final[j], 0, j), "VERTICAL", vk / (dz / 2.0), 0.0, 0.0, 0.0, 0.0]
            for j in cols
        ]
        for j in cols:
            for kdep in range(final[j]):
                for jj in (j - 1, j + 1):
                    if final[jj] <= kdep:
                        conn.append(
                            [(kdep, 0, jj), "HORIZONTAL", hk / (dx / 2.0), 0.0, 0.0,
                             dx / 2.0, dy]
                        )  # fmt: skip
        connectiondata += [[lak, i] + c for i, c in enumerate(conn)]

        # stage-volume-area table from the void above the pit floor
        lakebot = np.array([top_of(final[j]) for j in cols])
        stages = np.round(np.arange(lakebot.min(), top + 5.0 + 0.25, 0.5), 3)
        area = np.array([dx * dy * np.sum(lakebot < z) for z in stages])
        vol = np.concatenate(
            [[0.0], np.cumsum(0.5 * (area[1:] + area[:-1]) * np.diff(stages))]
        )
        fname = f"{name}.lak{lak + 1}.tab"
        flopy.mf6.ModflowUtllaktab(
            gwf,
            nrow=stages.size,
            ncol=3,
            table=list(zip(stages, vol, area)),
            filename=fname,
            pname=f"tab{lak + 1}",
        )
        packagedata.append([lak, lakebot.min(), len(conn)])
        tables.append([lak, fname])

    lakes = range(nlakes)
    perioddata = {
        0: [[lak, "STATUS", "INACTIVE"] for lak in lakes],
        1: [[lak, "STATUS", "ACTIVE"] for lak in lakes]
        + [[lak, "RAINFALL", rain] for lak in lakes]
        + [[lak, "EVAPORATION", evap] for lak in lakes]
        + [[0, "INFLOW", qin]],
        2: [[0, "INFLOW", 0.0]],
    }
    outlets = [
        [n, lakein, lakeout, "SILL", zsill, wsill, 0.0, 0.0]
        for n, (lakein, lakeout, zsill) in enumerate(sills)
    ]
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        implicit=True,
        time_conversion=tconv,
        save_flows=True,
        budget_filerecord=f"{name}.lak.bud",
        nlakes=nlakes,
        ntables=nlakes,
        noutlets=len(outlets),
        packagedata=packagedata,
        connectiondata=connectiondata,
        tables=tables,
        outlets=outlets,
        perioddata=perioddata,
    )
    obs = [(f"stage{n + 1}", "STAGE", (n,)) for n in lakes]
    obs += [(f"sill{n + 1}", "OUTLET", (n,)) for n in range(len(sills))]
    lak.obs.initialize(continuous={(f"{name}.lak.obs.bin", "binary"): obs})
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{name}.cbc",
        saverecord=[("BUDGET", "FREQUENCY", budget_frequency)],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    obs = flopy.utils.Mf6Obs(test.workspace / f"{name}.lak.obs.bin", isBinary=True)
    d = obs.get_data()
    active = d["STAGE1"] < 1e29  # the lakes are inactive in the first period
    d = d[active]
    h1, h2, h3 = d["STAGE1"], d["STAGE2"], d["STAGE3"]
    h = [h1, h2, h3]
    # flow over each sill in the downstream direction (lakein -> lakeout); the
    # OUTLET observation is the flow out of lakein as a negative number
    q = [-d["SILL1"], -d["SILL2"]]
    z1, z2 = sills[0][2], sills[1][2]
    t = d["totim"]
    tfill = periods[0][0] + periods[1][0]
    fill, drain = t <= tfill + 1e-6, t > tfill + 1e-6

    # the flow at every time matches the sill equation for the two stages
    for n, (lakein, lakeout, zsill) in enumerate(sills):
        qe = sill_flow(h[lakein], h[lakeout], zsill)
        assert np.allclose(q[n], qe, rtol=1e-6, atol=1e-10), np.c_[
            h[lakein], h[lakeout], q[n], qe
        ]

    # filling: the chain fills in order, 1 -> 2 -> 3, then coalesces
    def first(mask):
        assert mask.any()
        return t[np.argmax(mask)]

    t_spill1 = first(fill & (h1 > z1))  # lake 1 spills into lake 2
    t_spill2 = first(fill & (h2 > z2))  # lake 2 spills into lake 3
    t_join23 = first(fill & (h3 > z2))  # lakes 2 and 3 coalesce
    t_join123 = first(fill & (h2 > z1))  # all three coalesce
    assert t_spill1 < t_spill2 < t_join23 < t_join123, (
        t_spill1,
        t_spill2,
        t_join23,
        t_join123,
    )

    # before lake 1 reaches its crest, nothing flows over the sills; lake 3 is
    # still dry, and lake 2 has only the little groundwater that seeps into it
    # from the mound beneath lake 1
    before = fill & (t < t_spill1)
    assert before.sum() >= 3
    assert np.all(q[0][before] == 0.0) and np.all(q[1][before] == 0.0)
    assert np.all(h2[before] < 45.0) and np.all(h3[before] - 30.0 < 0.01)

    # while a lake spills into a lower lake, it is held just above its crest
    spill1 = fill & (t >= t_spill1) & (t < t_join123)
    assert spill1.sum() >= 5
    assert np.all(q[0][spill1] > 0.0)
    assert np.all(h1[spill1] - z1 < 0.01), h1[spill1]
    spill2 = fill & (t >= t_spill2) & (t < t_join23)
    assert spill2.sum() >= 3
    assert np.all(q[1][spill2] > 0.0)
    assert np.all(h2[spill2] - z2 < 0.01), h2[spill2]

    # coalesced lakes have one common stage
    join23 = (h2 > z2 + 0.1) & (h3 > z2 + 0.1)
    assert join23.sum() >= 10
    assert np.max(np.abs(h2[join23] - h3[join23])) < 1e-3
    join123 = (h1 > z1 + 0.1) & (h2 > z1 + 0.1)
    assert join123.sum() >= 10
    assert np.max(np.abs(h1[join123] - h2[join123])) < 1e-3
    assert h1[fill][-1] > 90.0

    # draining: the lakes separate at the sills, with some flow back from lake
    # 2 into lake 1 over sill 1, and each lake dries up
    assert np.any(q[0][drain] < -0.1)
    below = drain & (h1 < z1) & (h2 < z2) & (h3 < z2)
    assert below.sum() >= 10
    assert np.all(q[0][below] == 0.0) and np.all(q[1][below] == 0.0)
    for n, bot in enumerate((50.0, 40.0, 30.0)):
        assert np.isclose(h[n][-1], bot, atol=1e-3), (n + 1, h[n][-1])

    # the budget of each lake closes, including the signed sill flows
    bud = flopy.utils.CellBudgetFile(test.workspace / f"{name}.lak.bud")
    names = [n.decode().strip() for n in bud.get_unique_record_names()]
    assert "FLOW-JA-FACE" in names
    for tb in bud.get_times():
        net, gross = np.zeros(nlakes), np.zeros(nlakes)
        for text in names:
            for rec in bud.get_data(totim=tb, text=text):
                np.add.at(net, rec["node"] - 1, rec["q"])
                np.add.at(gross, rec["node"] - 1, np.abs(rec["q"]))
        assert np.all(np.abs(net) <= 1e-6 * np.maximum(gross, 1.0)), (tb, net)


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
