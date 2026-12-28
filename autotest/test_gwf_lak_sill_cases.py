"""SILL outlets with other outlet types, lake status, and input errors.

Two lakes sit on the surface of a cross section (1 row, 20 columns, 3 layers
of 10 m x 1 m x 5 m cells, top at 10 m). Each lake has vertical connections
to six cells of the top layer, and a SILL outlet with a crest at 12 m joins
the two lakes. General-head boundaries hold the water table at 3 m, below the
top layer, so the lakes are perched. After a steady-state first period with
the lakes inactive, a specified inflow to lake 1 fills it until it spills
over the sill into lake 2.

- sill-mixed: a WEIR outlet from lake 2 out of the model is listed before the
  SILL outlet. The two lakes coalesce and spill over the weir.
- sill-status: after lake 1 fills, the inflow stops and lake 2, then lake 1,
  has a constant stage, and then lake 2, then lake 1, is inactive. Flow goes
  both ways over the sill between an active and a constant-stage lake, and
  there is no flow while either lake is inactive.
- sill-lined: lake 2 has no aquifer connections (a lined basin described by
  a lake table). Its connected heads never change, so without the exclusion
  of sill-connected lakes in lak_set_legacy it would be switched to the
  substitution solver, which does not converge with a sill.
- sill-parallel: a second, wider SILL outlet with a higher crest joins the
  same two lakes and is listed with lake 2 as LAKEIN. Each sill carries its
  own flow, with its own sign.
- sill-steady: steady-state periods in which lake 1 first spills over the sill
  into lake 2, then the lakes coalesce, and then lake 1 is below the crest.
- sill-lakeout0, sill-samelake: a SILL outlet without a LAKEOUT, and with
  LAKEOUT equal to LAKEIN, are input errors.
- sill-mover: a SILL outlet as a mover provider is an input error, because
  the full sill flow is assembled on the LAKEOUT row.
- sill-forced: DEV_FORCE_LEGACY_LAKE for a lake connected by a sill is an
  input error.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "sill-mixed",
    "sill-status",
    "sill-lined",
    "sill-parallel",
    "sill-steady",
    "sill-lakeout0",
    "sill-samelake",
    "sill-mover",
    "sill-forced",
]
errors = {
    "sill-lakeout0": "MUST CONNECT TWO DIFFERENT LAKES",
    "sill-samelake": "MUST CONNECT TWO DIFFERENT LAKES",
    "sill-mover": "cannot provide water to a mover",
    "sill-forced": "FORCED ONTO THE SUBSTITUTION SOLVER",
}

ncol, nlay = 20, 3
dx, dy, top = 10.0, 1.0, 10.0
botm = [5.0, 0.0, -5.0]
hghb = 3.0
bedleak = 0.1
qin = 50.0  # inflow to lake 1
lakecols = [range(2, 8), range(12, 18)]
zsill, wsill = 12.0, dy
zweir, wweir = 14.0, dy
zsill2, wsill2 = 13.0, 2.0 * dy  # second sill in sill-parallel
qsteady = [3.0, 5.0, 2.0]  # inflow to lake 1 in each period of sill-steady
area2 = 6 * dx * dy  # surface area of lake 2 in sill-lined
cstage = [15.0, 13.0]  # constant stage of lake 2, then of lake 1, in sill-status
tconv = 86400.0
cd, grav = 0.61, 9.80665 * tconv**2


def periods_of(name):
    if name == "sill-status":
        return [(1.0, 1, 1.0)] + [(5.0, 5, 1.0)] * 5
    if name == "sill-lined":
        return [(1.0, 1, 1.0), (20.0, 1, 1.0)]
    if name == "sill-steady":
        return [(1.0, 1, 1.0)] * 4
    return [(1.0, 1, 1.0), (20.0, 10, 1.0)]


def weir_flow(h, z, w):
    d = np.maximum(h - z, 0.0)
    return 2.0 / 3.0 * cd * w * np.sqrt(2.0 * grav) * d**1.5


def sill_flow(h1, h2, zsill=zsill, wsill=wsill):
    """SILL flow from lake 1 (h1) to lake 2 (h2)."""
    hd = np.maximum(h1, h2) - zsill
    q = np.zeros_like(h1)
    on = hd > 0.0
    qw = weir_flow(np.maximum(h1, h2)[on], zsill, wsill)
    x = np.minimum(np.abs(h1[on] - h2[on]) / hd[on], 1.0)
    q[on] = np.sign(h1[on] - h2[on]) * qw * x * (2.0 - x)
    return q


def build_models(idx, test):
    name = cases[idx]
    periods = periods_of(name)
    nper = len(periods)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=nper, perioddata=periods)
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
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=dy, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0, k33=0.1)
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,
        sy=0.15,
        ss=1e-5,
        steady_state={0: True},
        transient={} if name == "sill-steady" else {1: True},
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hghb)
    flopy.mf6.ModflowGwfghb(
        gwf,
        stress_period_data=[
            [(k, 0, c), hghb, 10.0]
            for k in range(nlay)
            for c in (0, ncol - 1)
            if botm[k] < hghb
        ],
    )

    # lake connections; lake 2 has none in sill-lined
    nconn = [6, 0 if name == "sill-lined" else 6]
    conn = []
    for n in range(2):
        for i, c in enumerate(lakecols[n][: nconn[n]]):
            conn.append((n, i, (0, 0, c), "vertical", bedleak, 0.0, 0.0, 0.0, 0.0))
    packagedata = [(n, top, nconn[n]) for n in range(2)]

    lakein, lakeout = 0, 1
    if name == "sill-lakeout0":
        lakeout = -1
    elif name == "sill-samelake":
        lakeout = 0
    outlets = [(0, lakein, lakeout, "SILL", zsill, wsill, 0.0, 0.0)]
    if name == "sill-mixed":
        outlets = [
            (0, 1, -1, "WEIR", zweir, wweir, 0.0, 0.0),
            (1, lakein, lakeout, "SILL", zsill, wsill, 0.0, 0.0),
        ]
    isill = len(outlets) - 1
    if name == "sill-parallel":
        outlets.append((1, 1, 0, "SILL", zsill2, wsill2, 0.0, 0.0))

    active = [(n, "status", "active") for n in range(2)]
    perioddata = {
        0: [(n, "status", "inactive") for n in range(2)],
        1: active + [(0, "inflow", qin)],
    }
    if name == "sill-status":
        perioddata[2] = [
            (0, "inflow", 0.0),
            (1, "status", "constant"),
            (1, "stage", cstage[0]),
        ]
        perioddata[3] = [
            (1, "status", "active"),
            (0, "status", "constant"),
            (0, "stage", cstage[1]),
        ]
        perioddata[4] = [(0, "status", "active"), (1, "status", "inactive")]
        perioddata[5] = [(1, "status", "active"), (0, "status", "inactive")]
    if name == "sill-steady":
        for n, qs in enumerate(qsteady):
            perioddata[n + 1] = (active if n == 0 else []) + [(0, "inflow", qs)]

    kwargs = {}
    if name == "sill-lined":
        kwargs = {"ntables": 1, "tables": [(1, f"{name}.lak2.tab")]}
    if name == "sill-mover":
        kwargs = {"mover": True}
    if name == "sill-forced":
        kwargs = {"dev_force_legacy_lake": 2}
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        implicit=True,
        time_conversion=tconv,
        nlakes=2,
        noutlets=len(outlets),
        packagedata=packagedata,
        connectiondata=conn,
        outlets=outlets,
        perioddata=perioddata,
        budget_filerecord=f"{name}.lak.bud",
        pname="lak",
        **kwargs,
    )
    if name == "sill-lined":
        stages = np.linspace(top, top + 20.0, 21)
        flopy.mf6.ModflowUtllaktab(
            gwf,
            nrow=len(stages),
            ncol=3,
            table=[(s, area2 * (s - top), area2) for s in stages],
            filename=f"{name}.lak2.tab",
            parent_file=lak,
        )
    obs = [
        ("stage1", "STAGE", (0,)),
        ("stage2", "STAGE", (1,)),
        ("sill", "OUTLET", (isill,)),
    ]
    if name == "sill-mixed":
        obs.append(("weir", "OUTLET", (0,)))
    if name == "sill-parallel":
        obs.append(("sill2", "OUTLET", (1,)))
    lak.obs.initialize(continuous={(f"{name}.lak.obs.bin", "binary"): obs})
    if name == "sill-mover":
        flopy.mf6.ModflowGwfmvr(
            gwf,
            maxmvr=1,
            maxpackages=1,
            packages=[("lak",)],
            perioddata={1: [("lak", isill, "lak", 1, "FACTOR", 1.0)]},
        )
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord=f"{name}.cbc", saverecord=[("BUDGET", "ALL")]
    )
    return sim, None


def check_budget(test, name):
    """The budget of each lake closes, including the signed sill flow."""
    bud = flopy.utils.CellBudgetFile(test.workspace / f"{name}.lak.bud")
    names = [n.decode().strip() for n in bud.get_unique_record_names()]
    assert "FLOW-JA-FACE" in names
    for tb in bud.get_times():
        net, gross = np.zeros(2), np.zeros(2)
        for text in names:
            for rec in bud.get_data(totim=tb, text=text):
                np.add.at(net, rec["node"] - 1, rec["q"])
                np.add.at(gross, rec["node"] - 1, np.abs(rec["q"]))
        assert np.all(np.abs(net) <= 1e-6 * np.maximum(gross, 1.0)), (tb, net)


def check_output(idx, test):
    name = cases[idx]
    if name in errors:
        lst = " ".join((test.workspace / "mfsim.lst").read_text().split())
        assert errors[name] in lst, name
        return

    d = flopy.utils.Mf6Obs(
        test.workspace / f"{name}.lak.obs.bin", isBinary=True
    ).get_data()
    t = d["totim"]
    h1, h2 = d["STAGE1"], d["STAGE2"]
    on1, on2 = h1 < 1e29, h2 < 1e29  # a lake is inactive when its stage is 1e30
    both = on1 & on2
    # flow from lake 1 to lake 2; the OUTLET observation is the flow out of
    # lake 1 as a negative number
    q = -d["SILL"]

    # the sill flow matches the sill equation whenever both lakes are present,
    # and is zero while only lake 2 is inactive. While lake 1 is inactive the
    # observation has no value (it is reported as 3e30).
    qe = sill_flow(h1[both], h2[both])
    assert np.allclose(q[both], qe, rtol=1e-6, atol=1e-10), np.c_[
        t[both], h1[both], h2[both], q[both], qe
    ]
    assert np.all(q[on1 & ~on2] == 0.0), np.c_[t[on1 & ~on2], q[on1 & ~on2]]
    assert np.all(np.abs(q[~on1]) > 1e29), np.c_[t[~on1], q[~on1]]

    if name == "sill-mixed":
        # lake 1 spills into lake 2, the lakes coalesce, and lake 2 spills over
        # the weir, which matches the weir equation
        qweir, qwe = -d["WEIR"][both], weir_flow(h2[both], zweir, wweir)
        assert np.allclose(qweir, qwe, rtol=1e-6, atol=1e-10), np.c_[qweir, qwe]
        assert q.max() > 1.0 and qweir[-1] > 1.0
        assert h2[-1] > zweir and abs(h1[-1] - h2[-1]) < 1e-3

    if name == "sill-status":
        p = np.cumsum([per[0] for per in periods_of(name)])
        inper = [(t > p[k - 1] + 1e-6) & (t <= p[k] + 1e-6) for k in range(1, len(p))]
        fill, c2, c1, off2, off1 = inper
        # lake 1 spills over the sill while it fills
        assert q[fill].max() > 1.0
        # lake 2 at a constant stage above lake 1 drains into lake 1
        assert np.allclose(h2[c2], cstage[0]) and np.all(q[c2] < 0.0)
        assert h1[c2][-1] > zsill
        # lake 1 at a constant stage below lake 2 first receives water from
        # lake 2, and then supplies the seepage of lake 2 over the sill
        assert np.allclose(h1[c1], cstage[1]) and q[c1][0] < 0.0
        assert q[c1][-1] > 0.0 and abs(h2[c1][-1] - cstage[1]) < 1e-2
        # one lake inactive: no sill flow (checked above), the other is active
        assert np.all(~on2[off2]) and np.all(on1[off2])
        assert np.all(~on1[off1]) and np.all(on2[off1])

    if name == "sill-lined":
        # all the water lake 2 holds came over the sill, and the two lakes
        # coalesce
        assert q[-1] > 1.0 and h2[-1] > zsill
        assert abs(h1[-1] - h2[-1]) < 1e-3

    if name == "sill-parallel":
        # LAKEIN of the second sill is lake 2, so its OUTLET observation is
        # negative when water leaves lake 2; both sills carry water from
        # lake 1 to lake 2 once the lakes are above the higher crest
        q2 = d["SILL2"][both]
        q2e = sill_flow(h1[both], h2[both], zsill2, wsill2)
        assert np.allclose(q2, q2e, rtol=1e-6, atol=1e-10), np.c_[t[both], q2, q2e]
        assert np.any((q[both] > 1.0) & (q2 == 0.0))  # only the lower sill flows
        assert h2[-1] > zsill2 and q[-1] > 0.0 and q2[-1] > 0.0
        assert abs(h1[-1] - h2[-1]) < 1e-3

    if name == "sill-steady":
        (s1, s2), (c1, c2), (b1, b2) = zip(h1[1:], h2[1:])
        # lake 1 is held just above the crest and spills into lake 2
        assert zsill < s1 < zsill + 1e-2 and s2 < zsill and q[1] > 0.1
        # the lakes coalesce
        assert min(c1, c2) > zsill and abs(c1 - c2) < 1e-3
        # lake 1 is below the crest, and lake 2 receives no water
        assert top < b1 < zsill and q[3] == 0.0 and abs(b2 - top) < 1e-3

    check_budget(test, name)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        xfail=name in errors,
    )
    test.run()
