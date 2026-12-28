"""Two pit lakes that coalesce over a SILL outlet.

A cross section (1 row, 28 columns, 11 layers of 20 m x 1 m x 10 m cells, top
at 110 m) with two mine pits, adapted from a single pit-lake life-cycle model.
The void of each pit is inactive (IDOMAIN = 0) and is represented by a lake:

- lake 1, the west pit, is 80 m deep (bottom at 30 m);
- lake 2, the east pit, is 60 m deep (bottom at 50 m);
- a rock ridge between them has its crest at 70 m, the invert of a SILL
  outlet that connects the two lakes.

General-head boundaries on both sides hold the regional water table at 95 m.
In a steady-state first period the lakes are inactive and drains on the pit
floors dewater the aquifer. The drains are then removed, the lakes become
active (starting at their bottoms), and the pits flood from groundwater,
rainfall, and evaporation. The smaller east lake reaches the sill first and
spills into the west lake, which keeps rising until it reaches the sill.
From then on the two lakes rise together as one water body. In a final
period, the regional water table is lowered to 20 m, below both pits: the
lake drains into the aquifer, its stage falls below the crest, the lake
separates into two again, and each lake dries up.

- lak-sill: IMPLICIT formulation, the lakes respond separately, the east lake
  spills over the sill, the two lakes coalesce, and then separate and dry up.
- lak-sill-noimp: the same model without IMPLICIT, which is an input error
  because a SILL outlet requires the IMPLICIT option.
- lak-sill-lkt: the filling periods only, with a GWT model and LKT. The
  aquifer east of the ridge crest starts with solute, so the east lake fills
  with solute-bearing groundwater and passes solute to the west lake over the
  sill, against the direction of the outlet (LAKEIN is the west lake).
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["lak-sill", "lak-sill-noimp", "lak-sill-lkt"]

# pit depth, in layers, of each column, and the lake each column belongs to
final = np.array(
    [0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 8, 8, 7, 6, 5, 4, 4, 5, 6, 6, 6, 5, 4, 3, 2, 1, 0, 0]
)
lake_of = np.full(final.size, -1)
lake_of[2:16] = 0  # west pit (includes the western half of the ridge)
lake_of[16:26] = 1  # east pit (includes the eastern half of the ridge)
ncol, nlay = final.size, 11
dx, dy, dz, top = 20.0, 1.0, 10.0, 110.0
hk, vk, ss, sy = 1.0, 0.1, 1.0e-5, 0.15
hghb, drn_cond = 95.0, 100.0
rain, evap = 0.001, 0.004
hghb_dry = 20.0  # regional water table in the drying period, below both pits
zsill = 70.0
wsill = dy  # sill crest width (the thickness of the cross section)
tconv = 86400.0  # seconds per day, for the weir equation
periods = [(1.0, 1, 1.0), (365.0, 37, 1.0), (10 * 365.0, 20, 1.2), (6 * 365.0, 36, 1.0)]

# weir coefficient and gravitational acceleration used by LAK
cd, grav = 0.61, 9.80665 * tconv**2


def top_of(k):
    return top - dz * k


def bot_of(k):
    return top - dz * (k + 1)


def sill_flow(h1, h2):
    """SILL flow from lake 1 to lake 2 (positive from lake 1 to lake 2)."""
    hd = np.maximum(h1, h2) - zsill
    q = np.zeros_like(h1)
    on = hd > 0.0
    qw = 2.0 / 3.0 * cd * wsill * np.sqrt(2.0 * grav) * hd[on] ** 1.5
    x = np.minimum(np.abs(h1[on] - h2[on]) / hd[on], 1.0)
    q[on] = np.sign(h1[on] - h2[on]) * qw * x * (2.0 - x)
    return q


def build_models(idx, test):
    name = cases[idx]
    implicit = "noimp" not in name
    transport = "lkt" in name
    # the transport case stops before the drying period
    pers = periods[:3] if transport else periods

    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name="mf6", sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(pers), perioddata=pers)
    # the solver settings are explicit; backtracking is not needed, and is on in
    # one case to check that the sill coupling also converges with it
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-6,
        outer_maximum=200,
        under_relaxation="DBD",
        under_relaxation_theta=0.8,
        under_relaxation_kappa=0.1,
        under_relaxation_gamma=0.0,
        under_relaxation_momentum=0.0,
        backtracking_number=20 if name == "lak-sill" else 0,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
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
    ghb_dry = [
        ((k, 0, j), hghb_dry, cond)
        for k in range(nlay)
        if bot_of(k) < hghb_dry
        for j in (0, ncol - 1)
    ]
    ghbspd = {0: ghb} if transport else {0: ghb, 3: ghb_dry}
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghbspd)
    drn = [
        ((final[j], 0, j), top_of(final[j]), drn_cond)
        for j in range(ncol)
        if lake_of[j] >= 0
    ]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data={0: drn, 1: []})

    # lake connections: the pit floor below each lake column and the pit walls
    packagedata, connectiondata, tables = [], [], []
    for lak in (0, 1):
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
        stages = np.round(np.arange(lakebot.min(), 115.0 + 0.25, 0.5), 3)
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

    perioddata = {
        0: [[0, "STATUS", "INACTIVE"], [1, "STATUS", "INACTIVE"]],
        1: [[0, "STATUS", "ACTIVE"], [1, "STATUS", "ACTIVE"]]
        + [[lak, "RAINFALL", rain] for lak in (0, 1)]
        + [[lak, "EVAPORATION", evap] for lak in (0, 1)],
    }
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        implicit=implicit,
        time_conversion=tconv,
        save_flows=True,
        budget_filerecord=f"{name}.lak.bud",
        nlakes=2,
        ntables=2,
        noutlets=1,
        packagedata=packagedata,
        connectiondata=connectiondata,
        tables=tables,
        outlets=[[0, 0, 1, "SILL", zsill, wsill, 0.0, 0.0]],
        perioddata=perioddata,
    )
    obs = [
        ("stage1", "STAGE", (0,)),
        ("stage2", "STAGE", (1,)),
        ("sill", "OUTLET", (0,)),
    ]
    lak.obs.initialize(continuous={(f"{name}.lak.obs.bin", "binary"): obs})
    # the transport case saves budgets every third step, in both models
    budrec = [("BUDGET", "FREQUENCY", 3)] if transport else [("BUDGET", "ALL")]
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord=f"{name}.cbc", saverecord=budrec)
    if transport:
        build_transport(sim, gwf, lak, idomain)
    return sim, None


def build_transport(sim, gwf, lak, idomain):
    sim.register_ims_package(sim.get_package("ims"), [gwf.name])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(
        sim,
        filename="gwt.ims",
        outer_dvclose=1e-8,
        outer_maximum=25,
        under_relaxation="NONE",
        backtracking_number=0,
        linear_acceleration="BICGSTAB",
        inner_dvclose=1e-10,
        inner_maximum=100,
        rcloserecord=[1e-8, "strict"],
        relaxation_factor=0.0,
        preconditioner_levels=0,
        preconditioner_drop_tolerance=0.0,
        number_orthogonalizations=0,
    )
    sim.register_ims_package(ims, [gwt.name])
    flopy.mf6.ModflowGwtdis(
        gwt,
        nlay=nlay,
        nrow=1,
        ncol=ncol,
        delr=dx,
        delc=dy,
        top=top,
        botm=[bot_of(k) for k in range(nlay)],
        idomain=idomain,
    )
    c0 = np.zeros((nlay, 1, ncol))
    c0[:, :, 16:] = 100.0  # solute in the aquifer east of the ridge crest
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtmst(gwt, porosity=sy)
    flopy.mf6.ModflowGwtssm(gwt)
    lkt = flopy.mf6.ModflowGwtlkt(
        gwt,
        flow_package_name=lak.package_name,
        packagedata=[[0, 0.0], [1, 0.0]],
        save_flows=True,
        budget_filerecord="gwt.lkt.bud",
    )
    obs = [("c1", "CONCENTRATION", (0,)), ("c2", "CONCENTRATION", (1,))]
    lkt.obs.initialize(continuous={("gwt.lkt.obs.bin", "binary"): obs})
    flopy.mf6.ModflowGwtoc(
        gwt, budget_filerecord="gwt.cbc", saverecord=[("BUDGET", "FREQUENCY", 3)]
    )
    flopy.mf6.ModflowGwfgwt(
        sim, exgtype="GWF6-GWT6", exgmnamea=gwf.name, exgmnameb=gwt.name
    )


def check_transport(name, test):
    # concentration of each lake at the end of every time step
    c = flopy.utils.Mf6Obs(test.workspace / "gwt.lkt.obs.bin", isBinary=True).get_data()
    conc = {t: (c1, c2) for t, c1, c2 in zip(c["totim"], c["C1"], c["C2"])}
    lakbud = flopy.utils.CellBudgetFile(test.workspace / f"{name}.lak.bud")
    lktbud = flopy.utils.CellBudgetFile(test.workspace / "gwt.lkt.bud")
    names = [n.decode().strip() for n in lktbud.get_unique_record_names()]
    nspill = 0
    for t in lktbud.get_times():
        # the solute that crosses the sill is the sill flow times the
        # concentration of the upstream lake
        flow = lakbud.get_data(totim=t, text="FLOW-JA-FACE")[0]
        mass = lktbud.get_data(totim=t, text="FLOW-JA-FACE")[0]
        for rq, rm in zip(flow, mass):
            assert (rq["node"], rq["node2"]) == (rm["node"], rm["node2"])
            cup = conc[t][rm["node"] - 1] if rq["q"] < 0 else conc[t][rm["node2"] - 1]
            assert np.isclose(rm["q"], rq["q"] * cup, rtol=1e-6, atol=1e-10), (
                t,
                rq,
                rm,
                conc[t],
            )
            if rq["node"] == 1 and rq["q"] > 1e-6:
                nspill += 1  # water and solute move east to west
        # the solute budget of each lake closes
        net, gross = np.zeros(2), np.zeros(2)
        for text in names:
            for rec in lktbud.get_data(totim=t, text=text):
                np.add.at(net, rec["node"] - 1, rec["q"])
                np.add.at(gross, rec["node"] - 1, np.abs(rec["q"]))
        assert np.all(np.abs(net) <= 1e-6 * np.maximum(gross, 1e-6)), (t, net)
    assert nspill >= 4


def check_output(idx, test):
    name = cases[idx]
    if "noimp" in name:
        lst = (test.workspace / "mfsim.lst").read_text()
        assert "REQUIRES THE IMPLICIT OPTION" in lst
        return
    if "lkt" in name:
        check_transport(name, test)
        return

    obs = flopy.utils.Mf6Obs(test.workspace / f"{name}.lak.obs.bin", isBinary=True)
    d = obs.get_data()
    active = d["STAGE1"] < 1e29  # the lakes are inactive in the first period
    h1, h2, q = d["STAGE1"][active], d["STAGE2"][active], d["SILL"][active]
    # filling (periods 2 and 3) and drying (period 4)
    tdry = sum(p[0] for p in periods[:3])
    fill = d["totim"][active] <= tdry + 1e-6
    dry = ~fill
    # the OUTLET observation is the flow out of lake 1 as a negative number;
    # it is positive when the sill carries water from lake 2 into lake 1
    q12 = -q

    # the flow at every time matches the sill equation for the two stages
    assert np.allclose(q12, sill_flow(h1, h2), rtol=1e-6, atol=1e-10), np.c_[
        h1, h2, q12, sill_flow(h1, h2)
    ]

    # 1. separate lakes: no sill flow while both stages are below the crest,
    #    and the two lakes respond differently
    below = (h1 < zsill) & (h2 < zsill)
    assert below.sum() >= 5
    assert np.all(q12[below] == 0.0)
    assert np.max(np.abs(h1[below] - h2[below])) > 5.0

    # 2. spilling: the east lake is above the crest and the west lake is not;
    #    water flows east to west at the free-weir rate, which holds the east
    #    lake just above the crest
    spill = fill & (h2 > zsill) & (h1 < zsill)
    assert spill.sum() >= 3, spill.sum()
    assert np.all(q12[spill] < 0.0)
    assert np.all(h2[spill] - zsill < 0.01), h2[spill]

    # 3. coalesced: both lakes above the crest have one common stage
    both = (h1 > zsill + 0.1) & (h2 > zsill + 0.1)
    assert both.sum() >= 10
    assert np.max(np.abs(h1[both] - h2[both])) < 1e-3
    assert h1[fill][-1] > 90.0

    # 4. drying: the common stage falls below the crest, the lake separates
    #    into two lakes with no flow over the sill, and each dries up
    split = dry & (h1 < zsill) & (h2 < zsill)
    assert split.sum() >= 10
    assert np.all(q12[split] == 0.0)
    assert np.isclose(h1[-1], 30.0, atol=1e-3), h1[-1]
    assert np.isclose(h2[-1], 50.0, atol=1e-3), h2[-1]

    # the budget of each lake closes, including the signed sill flow
    bud = flopy.utils.CellBudgetFile(test.workspace / f"{name}.lak.bud")
    names = [n.decode().strip() for n in bud.get_unique_record_names()]
    assert "FLOW-JA-FACE" in names
    for t in bud.get_times():
        net, gross = np.zeros(2), np.zeros(2)
        for text in names:
            for rec in bud.get_data(totim=t, text=text):
                np.add.at(net, rec["node"] - 1, rec["q"])
                np.add.at(gross, rec["node"] - 1, np.abs(rec["q"]))
        assert np.all(np.abs(net) <= 1e-6 * np.maximum(gross, 1.0)), (t, net)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        xfail="noimp" in name,
    )
    test.run()
