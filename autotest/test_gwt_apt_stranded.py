"""
Tests stranded mass in the LKT and SFT Packages, which holds the solute of a
lake or reach that goes dry and returns it as the feature rewets.

Cases:
  - lake          : a lake on an impermeable bed evaporates dry and is refilled
                    by rainfall; all of its solute is held while it is dry and
                    is returned in proportion to the volume regained, relative
                    to its largest volume before it went dry.
  - lake_legacy   : the same lake with LEGACY_STORAGE in MST cannot be solved
                    once the lake has no water (xfail).
  - reach         : the inflow to three reaches stops, so they go dry, and then
                    resumes with clean water; the solute of each reach is held
                    and returned when the reach refills.
  - lake_retry    : the same lake, with adaptive time steps and a transport
                    solution allowed one outer iteration, so that the first
                    time step of the refill fails and is repeated with a
                    shorter length; the held mass starts again from where the
                    time step began, so the solute is still conserved.
  - reach_retry   : the same reaches, with adaptive time steps and a
                    transport solution allowed one outer iteration, so that
                    time steps, including the first of the refill, fail and are
                    repeated with shorter lengths; each reach refills from no
                    volume and returns all of its held mass.
  - lake_cycles   : the lake evaporates dry, refills to 2,000 of the 10,000 m3
                    it held, and then either goes dry again (redry) or falls to
                    1,000 m3 without going dry (rise_fall) before it refills;
                    the held mass stays spread over the 10,000 m3, so it is
                    returned only above the highest volume regained, and all
                    of it once the lake regains 10,000 m3.
  - energy        : the LKE Package of a GWE model is not set to hold the
                    energy of a lake that goes dry.
  - lake_restart  : the rise_fall lake is run in two parts, the second
                    starting from the stage, concentration, and STRANDED_STATE
                    file of the first, while the lake is dry (dry) or has
                    fallen after a partial refill (fallen); its volume,
                    concentration, and held mass match one continuous run.
  - reach_restart : the reaches are run in two parts, split while they are dry;
                    the second matches one continuous run.
  - state_errors  : a STRANDED_STATE FILEIN file without a record, with the
                    wrong number of lakes, or with LEGACY_STORAGE is an input
                    error (xfail).
  - lake_tolerance: a negative STRANDED_TOLERANCE is an input error (xfail).
"""

import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cinit = 100.0


def add_ims(sim, fname):
    return flopy.mf6.ModflowIms(
        sim,
        complexity="moderate",
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        linear_acceleration="bicgstab",
        filename=fname,
    )


def add_gwf(sim, nlay, botm, idomain):
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(add_ims(sim, "gwf.ims"), ["gwf"])
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=1,
        ncol=3,
        delr=100.0,
        delc=100.0,
        top=10.0,
        botm=botm,
        idomain=idomain,
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=4.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(nlay - 1, 0, 0), 4.0], [(nlay - 1, 0, 2), 4.0]]
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="gwf.cbc",
        saverecord=[("BUDGET", "ALL")],
    )
    return gwf


def add_gwt(sim, nlay, botm, idomain, legacy=False):
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    sim.register_ims_package(add_ims(sim, "gwt.ims"), ["gwt"])
    flopy.mf6.ModflowGwtdis(
        gwt,
        nlay=nlay,
        nrow=1,
        ncol=3,
        delr=100.0,
        delc=100.0,
        top=10.0,
        botm=botm,
        idomain=idomain,
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3, legacy_storage=legacy)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="gwt.ucn",
        budget_filerecord="gwt.cbc",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return gwt


# the default lake periods: (length, time steps, evaporation, rainfall)
lake_periods = [
    (10.0, 10, 0.0, 0.0),
    (10.0, 10, 0.2, 0.0),
    (10.0, 10, 0.0, 0.0),
    (10.0, 10, 0.0, 0.15),
]


def lake_model(
    ws, strand=True, periods=lake_periods, stage=6.0, conc=cinit, lkt_kwargs=None
):
    """A lake on an impermeable bed, so that it loses water only to
    evaporation; by default it evaporates dry over the second period and
    refills in the fourth."""
    sim = flopy.mf6.MFSimulation(sim_name="lake", sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim, nper=len(periods), perioddata=[(p[0], p[1], 1.0) for p in periods]
    )
    idomain = np.ones((2, 1, 3), dtype=int)
    idomain[0, 0, 1] = 0
    botm = [5.0, 0.0]
    gwf = add_gwf(sim, 2, botm, idomain)
    flopy.mf6.ModflowGwflak(
        gwf,
        pname="LAK-1",
        save_flows=True,
        nlakes=1,
        noutlets=0,
        packagedata=[[0, stage, 1]],
        connectiondata=[[0, 0, (1, 0, 1), "vertical", 0.0, 0.0, 0.0, 0.0, 0.0]],
        perioddata={
            k: [[0, "evaporation", p[2]], [0, "rainfall", p[3]]]
            for k, p in enumerate(periods)
        },
        budget_filerecord="gwf.lak.bud",
    )
    gwt = add_gwt(sim, 2, botm, idomain, legacy=not strand)
    kwargs = {}
    if strand:
        kwargs.update(observations={"lkt.obs.csv": [("held", "storage-stranded", 1)]})
    kwargs.update(lkt_kwargs or {})
    flopy.mf6.ModflowGwtlkt(
        gwt,
        flow_package_name="LAK-1",
        packagedata=[[0, conc]],
        print_flows=True,
        budget_filerecord="gwt.lkt.bud",
        concentration_filerecord="gwt.lkt.conc",
        pname="LKT-1",
        **kwargs,
    )
    return sim


# the default reach periods: (inflow, inflow concentration)
reach_periods = [(100.0, cinit), (0.0, cinit), (100.0, 0.0)]


def reach_model(ws, strand=True, periods=reach_periods, conc=0.0, sft_kwargs=None):
    """Three reaches whose inflow stops in the second period, so that they go
    dry, and resumes with clean water in the third."""
    sim = flopy.mf6.MFSimulation(sim_name="reach", sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim, nper=len(periods), perioddata=[(5.0, 5, 1.0)] * len(periods)
    )
    idomain = np.ones((1, 1, 3), dtype=int)
    botm = [0.0]
    gwf = add_gwf(sim, 1, botm, idomain)
    # streambed conductance is zero, so the reaches exchange no water with the
    # aquifer
    pd = [
        [i, (0, 0, i), 100.0, 10.0, 1e-3, 9.0, 1.0, 0.0, 0.03, 1 if i != 1 else 2]
        + [1.0, 0]
        for i in range(3)
    ]
    flopy.mf6.ModflowGwfsfr(
        gwf,
        pname="SFR-1",
        save_flows=True,
        nreaches=3,
        packagedata=pd,
        connectiondata=[[0, -1], [1, 0, -2], [2, 1]],
        perioddata={k: [[0, "inflow", p[0]]] for k, p in enumerate(periods)},
        budget_filerecord="gwf.sfr.bud",
    )
    gwt = add_gwt(sim, 1, botm, idomain, legacy=not strand)
    flopy.mf6.ModflowGwtsft(
        gwt,
        flow_package_name="SFR-1",
        packagedata=[[i, c] for i, c in enumerate(np.broadcast_to(conc, 3))],
        reachperioddata={k: [[0, "inflow", p[1]]] for k, p in enumerate(periods)},
        print_flows=True,
        budget_filerecord="gwt.sft.bud",
        concentration_filerecord="gwt.sft.conc",
        pname="SFT-1",
        **(sft_kwargs or {}),
    )
    return sim


def feature_series(ws, flowbud, transportbud, conc, strand):
    """Volume, concentration, and held mass of each feature at each time."""
    fb = flopy.utils.CellBudgetFile(ws / flowbud, precision="double")
    vol = np.array([r["VOLUME"] for r in fb.get_data(text="STORAGE")])
    cf = flopy.utils.HeadFile(ws / conc, text="CONCENTRATION")
    c = np.array([cf.get_data(totim=t).flatten() for t in cf.get_times()])
    held = np.zeros_like(vol)
    if strand:
        tb = flopy.utils.CellBudgetFile(ws / transportbud, precision="double")
        held = np.array([r["MASS"] for r in tb.get_data(text="STORAGE-STRANDED")])
    return vol, c, held


def assert_package_budget_closes(ws, pname):
    text = (ws / "gwt.lst").read_text()
    disc = re.findall(
        rf"{pname} BUDGET.*?PERCENT DISCREPANCY\s*=\s*([-+0-9.Ee]+)", text, re.S
    )
    assert disc, f"no {pname} budget in gwt.lst"
    disc = np.abs(np.array(disc, dtype=float))
    assert np.all(disc < 1e-2), f"{pname} budget does not close {disc}"


def assert_held(ws, pname):
    text = (ws / "gwt.lst").read_text()
    note = "WILL HOLD THE MASS OF A FEATURE THAT GOES DRY" in " ".join(text.split())
    assert note, "the package did not report that it holds mass"
    held = re.search(rf"{pname} BUDGET.*?STORAGE-STRANDED", text, re.S) is not None
    assert held, f"no STORAGE-STRANDED term in the {pname} budget"


def test_lake(function_tmpdir, targets):
    def build(test):
        return lake_model(test.workspace)

    def check(test):
        ws = test.workspace
        assert_package_budget_closes(ws, "LKT-1")
        assert_held(ws, "LKT-1")
        vol, c, held = feature_series(
            ws, "gwf.lak.bud", "gwt.lkt.bud", "gwt.lkt.conc", True
        )
        vol, c, held = vol[:, 0], c[:, 0], held[:, 0]
        total = vol * c + held
        mass0 = 10000.0 * cinit
        # the lake and the mass it holds keep all of the solute
        assert np.allclose(total, mass0, rtol=1e-6), f"mass not conserved {total}"
        # all of it is held while the lake is dry
        dry = vol <= 0.0
        assert dry.any(), "the lake did not go dry"
        assert np.allclose(held[dry], mass0, rtol=1e-6), f"held {held[dry]}"
        # the first refill step regains 1,500 of the 10,000 m3 the lake held
        # before it went dry, its largest volume, so 15 percent of it returns
        first = np.argmax(~dry & (np.arange(dry.size) > np.argmax(dry)))
        assert np.isclose(vol[first], 1500.0), f"volume {vol[first]}"
        assert np.isclose(held[first], 0.85 * mass0, rtol=1e-6), f"{held[first]}"
        # the rest has returned once the lake regains 10,000 m3
        full = first + np.argmax(vol[first:] >= 10000.0)
        assert np.isclose(held[full - 1], 0.1 * mass0, rtol=1e-6), (
            f"held before the lake refills {held[full - 1]}"
        )
        assert np.isclose(held[full], 0.0, atol=1e-6), f"held {held[full]}"
        # the stranded observation is the rate to the held mass, so over the
        # 1-d time step in which the lake dries it is the whole mass
        obs = np.genfromtxt(ws / "lkt.obs.csv", delimiter=",", names=True)
        assert np.isclose(obs["HELD"].min(), -mass0 / 1.0, rtol=1e-6), (
            f"stranded observation {obs['HELD'].min()} expected {-mass0}"
        )

    TestFramework(
        name="lake",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


# the lake holds 10,000 m3 over 10,000 m2, so 0.1 m/d is 1,000 m3/d
lake_cycles = {
    # evaporates dry, refills to 2,000 m3, evaporates dry again, and refills
    "redry": [
        (10.0, 10, 0.0, 0.0),
        (10.0, 10, 0.2, 0.0),
        (2.0, 2, 0.0, 0.1),
        (2.0, 2, 0.1, 0.0),
        (10.0, 10, 0.0, 0.1),
    ],
    # evaporates dry, refills to 2,000 m3, falls to 1,000 m3, and refills
    "rise_fall": [
        (10.0, 10, 0.0, 0.0),
        (10.0, 10, 0.2, 0.0),
        (2.0, 2, 0.0, 0.1),
        (1.0, 1, 0.1, 0.0),
        (9.0, 9, 0.0, 0.1),
    ],
}


@pytest.mark.parametrize("case", list(lake_cycles))
def test_lake_cycles(function_tmpdir, targets, case):
    periods = lake_cycles[case]

    def build(test):
        return lake_model(test.workspace, True, periods=periods)

    def check(test):
        ws = test.workspace
        assert_package_budget_closes(ws, "LKT-1")
        vol, c, held = feature_series(
            ws, "gwf.lak.bud", "gwt.lkt.bud", "gwt.lkt.conc", True
        )
        vol, c, held = vol[:, 0], c[:, 0], held[:, 0]
        mass0 = 10000.0 * cinit
        total = vol * c + held
        assert np.allclose(total, mass0, rtol=1e-6), f"mass not conserved {total}"
        # the held mass is spread over the 10,000 m3 the lake held before it
        # first went dry. A lake that goes dry again holds all of the solute
        # again, and returns it in proportion to the volume regained from
        # empty; a lake that only falls returns nothing until it climbs back
        # above the 2,000 m3 it first regained.
        refill = np.arange(vol.size) >= vol.size - periods[-1][1]
        expected = mass0 * (1.0 - vol / 10000.0)
        if case == "rise_fall":
            expected = np.minimum(0.8 * mass0, expected)
        assert np.allclose(held[refill], expected[refill], rtol=1e-6, atol=1e-3), (
            f"held {held[refill]} expected {expected[refill]}"
        )
        assert np.isclose(vol[-1], 10000.0), f"volume {vol[-1]}"
        assert np.isclose(held[-1], 0.0, atol=1e-3), f"held at the end {held[-1]}"

    TestFramework(
        name="lake",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def test_lake_retry(function_tmpdir, targets):
    def build(test):
        sim = lake_model(test.workspace, True)
        # a last 1-d period follows the refill, so that the repeated time step
        # is not in the last period of the simulation
        tdis = sim.get_package("tdis")
        tdis.nper.set_data(5)
        tdis.perioddata.set_data([(10.0, 10, 1.0)] * 4 + [(1.0, 1, 1.0)])
        # the refill period starts with a single 10-d time step, and a step
        # that fails is repeated with a quarter of its length
        tdis.ats.initialize(
            maxats=1,
            perioddata=[(3, 10.0, 1.0e-3, 10.0, 1.0, 4.0)],
            filename="lake.ats",
        )
        # one outer iteration converges only if the lake concentration changes
        # by less than 420 g/m3: the 10-d step returns all of the held mass
        # into 15,000 m3 and fails, and the 2.5-d step returns 37.5 percent of
        # it into 3,750 m3 and converges
        ims = sim.get_solution_package("gwt.ims")
        ims.outer_maximum.set_data(1)
        ims.outer_dvclose.set_data(420.0)
        return sim

    def check(test):
        ws = test.workspace
        listing = (ws / "mfsim.lst").read_text()
        assert "Failed solution for step" in listing, "no time step was repeated"
        assert_package_budget_closes(ws, "LKT-1")
        vol, c, held = feature_series(
            ws, "gwf.lak.bud", "gwt.lkt.bud", "gwt.lkt.conc", True
        )
        vol, c, held = vol[:, 0], c[:, 0], held[:, 0]
        mass0 = 10000.0 * cinit
        total = vol * c + held
        assert np.allclose(total, mass0, rtol=1e-6), f"mass not conserved {total}"
        assert np.isclose(held[-1], 0.0, atol=1e-6), f"held at the end {held[-1]}"

    TestFramework(
        name="lake",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def test_lake_legacy(function_tmpdir, targets):
    def build(test):
        return lake_model(test.workspace, False)

    def check(test):
        assert "convergence failure" in (test.workspace / "mfsim.lst").read_text()

    TestFramework(
        name="lake",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
        xfail=True,
    ).run()


def test_reach(function_tmpdir, targets):
    def build(test):
        return reach_model(test.workspace)

    def check(test):
        ws = test.workspace
        assert_package_budget_closes(ws, "SFT-1")
        assert_held(ws, "SFT-1")
        vol, c, held = feature_series(
            ws, "gwf.sfr.bud", "gwt.sft.bud", "gwt.sft.conc", True
        )
        # the reaches go dry in the first time step of the second period and
        # hold the solute they had at the end of the first
        last_wet, first_dry = 4, 5
        assert np.all(vol[first_dry] == 0.0), f"reaches not dry {vol[first_dry]}"
        expected = vol[last_wet] * c[last_wet]
        assert np.allclose(held[first_dry], expected, rtol=1e-6), (
            f"held {held[first_dry]} expected {expected}"
        )
        # each reach refills to its largest volume before it went dry, so all
        # of it returns in the first time step of the third period
        assert np.allclose(held[10], 0.0, atol=1e-6), f"held after refill {held[10]}"

    TestFramework(
        name="reach",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def test_reach_retry(function_tmpdir, targets):
    def build(test):
        sim = reach_model(test.workspace, True)
        # a last 1-d period follows the refill, so that a repeated time step
        # is not in the last period of the simulation
        tdis = sim.get_package("tdis")
        tdis.nper.set_data(4)
        tdis.perioddata.set_data([(5.0, 5, 1.0)] * 3 + [(1.0, 1, 1.0)])
        # each period starts with a single 5-d time step, and a step that
        # fails is repeated with a quarter of its length
        tdis.ats.initialize(
            maxats=3,
            perioddata=[(k, 5.0, 1.0e-3, 5.0, 1.0, 4.0) for k in range(3)],
            filename="reach.ats",
        )
        # one outer iteration converges only if the concentration of a reach
        # changes by less than 1 g/m3, so the long time steps fail, including
        # the first of the refill
        ims = sim.get_solution_package("gwt.ims")
        ims.outer_maximum.set_data(1)
        ims.outer_dvclose.set_data(1.0)
        return sim

    def check(test):
        ws = test.workspace
        listing = (ws / "mfsim.lst").read_text()
        assert "Failed solution for step 1 and period 3" in listing, (
            "the first time step of the refill was not repeated"
        )
        assert_package_budget_closes(ws, "SFT-1")
        vol, c, held = feature_series(
            ws, "gwf.sfr.bud", "gwt.sft.bud", "gwt.sft.conc", True
        )
        dry = np.all(vol == 0.0, axis=1)
        assert dry.any(), "the reaches did not go dry"
        assert np.all(held[dry] > 0.0), "no mass was held while the reaches were dry"
        # each reach regains its whole volume in the first time step after the
        # inflow resumes, from no volume, and returns all of its held mass
        refilled = np.flatnonzero(dry)[-1] + 1
        assert np.allclose(held[refilled], 0.0, atol=1e-6), (
            f"held after the refill {held[refilled]}"
        )

    TestFramework(
        name="reach",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def test_energy(function_tmpdir, targets):
    def build(test):
        ws = test.workspace
        sim = flopy.mf6.MFSimulation(sim_name="energy", sim_ws=ws, exe_name="mf6")
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
        idomain = np.ones((2, 1, 3), dtype=int)
        idomain[0, 0, 1] = 0
        botm = [5.0, 0.0]
        gwf = add_gwf(sim, 2, botm, idomain)
        flopy.mf6.ModflowGwflak(
            gwf,
            pname="LAK-1",
            nlakes=1,
            noutlets=0,
            packagedata=[[0, 6.0, 1]],
            connectiondata=[[0, 0, (1, 0, 1), "vertical", 0.0, 0.0, 0.0, 0.0, 0.0]],
        )
        gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
        sim.register_ims_package(add_ims(sim, "gwe.ims"), ["gwe"])
        flopy.mf6.ModflowGwedis(
            gwe,
            nlay=2,
            nrow=1,
            ncol=3,
            delr=100.0,
            delc=100.0,
            top=10.0,
            botm=botm,
            idomain=idomain,
        )
        flopy.mf6.ModflowGweic(gwe, strt=10.0)
        flopy.mf6.ModflowGweest(
            gwe, porosity=0.3, heat_capacity_solid=800.0, density_solid=2600.0
        )
        flopy.mf6.ModflowGweadv(gwe)
        flopy.mf6.ModflowGwessm(gwe)
        flopy.mf6.ModflowGwelke(
            gwe,
            flow_package_name="LAK-1",
            packagedata=[[0, 10.0, 1.0, 1.0]],
            pname="LKE-1",
            filename="gwe.lke",
        )
        flopy.mf6.ModflowGwfgwe(
            sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe"
        )
        return sim

    def check(test):
        listing = " ".join((test.workspace / "gwe.lst").read_text().split())
        assert "WILL HOLD THE MASS OF A FEATURE THAT GOES DRY" not in listing

    TestFramework(
        name="energy",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


# records of the STRANDED_STATE file of a LKT or SFT Package, with the name of
# the auxiliary column that holds the value of each feature
STATE_RECORDS = {
    "DATA-STRAND-MASS": "mass",
    "DATA-STRAND-VOL": "volume",
    "DATA-LARGEST-VOL": "volume",
}


def last_state(path):
    """Number of saved times and the last value of each STRANDED_STATE record."""
    cbc = flopy.utils.CellBudgetFile(path, precision="double")
    last = {
        name: cbc.get_data(text=name)[-1][aux] for name, aux in STATE_RECORDS.items()
    }
    return len(cbc.get_times()), last


def write_state(path, state, nfeatures=1):
    """Write a STRANDED_STATE file for one time step; state maps a record name to
    its values, and a record that is not given is left out."""
    entry = np.dtype([("id1", "<i4"), ("id2", "<i4"), ("q", "<f8"), ("aux", "<f8")])
    with open(path, "wb") as f:
        for name, value in state.items():
            np.array([1, 1], "<i4").tofile(f)
            f.write(name.rjust(16).encode())
            np.array([nfeatures, 1, -1, 6], "<i4").tofile(f)
            np.array([1.0, 1.0, 1.0], "<f8").tofile(f)
            for text in ("GWT", "LKT-1", "GWT", "LKT-1"):
                f.write(text.ljust(16).encode())
            np.array([2], "<i4").tofile(f)
            f.write(STATE_RECORDS[name].rjust(16).encode())
            np.array([nfeatures], "<i4").tofile(f)
            data = np.zeros(nfeatures, dtype=entry)
            data["id1"] = data["id2"] = np.arange(1, nfeatures + 1)
            data["aux"] = value
            data.tofile(f)


def run_restart(ws, exe, model, split, periods, series, start):
    """Run a model continuously and in two parts split after period split, the
    second part reading the STRANDED_STATE file of the first."""
    key = "lkt_kwargs" if model is lake_model else "sft_kwargs"
    out = {"stranded_state_filerecord": [("gwt.state",)], "stranded_tolerance": 1e-8}
    if model is lake_model:
        out["observations"] = None

    def run(path, prds, **kw):
        sim = model(path, True, periods=prds, **kw)
        sim.exe_name = exe
        sim.write_simulation(silent=True)
        success, _ = sim.run_simulation(silent=True)
        assert success, f"{path} did not run"
        return series(path)

    full = run(ws / "full", periods, **{key: out})
    first = run(ws / "first", periods[:split], **{key: out})
    nsaved, saved = last_state(ws / "first" / "gwt.state")
    filein = dict(out)
    filein.pop("stranded_state_filerecord")
    filein["stranded_state_fileinrecord"] = [("../first/gwt.state",)]
    second = run(ws / "second", periods[split:], **start(first), **{key: filein})
    return full, first, second, nsaved, saved


def assert_restart_matches(full, second):
    nsteps = second[0].shape[0]
    for name, a, b in zip(("volume", "concentration", "held"), full, second):
        assert np.allclose(a[-nsteps:], b, rtol=1e-9, atol=1e-6), (
            f"{name} after the restart {b} != continuous {a[-nsteps:]}"
        )


@pytest.mark.parametrize("case", ["dry", "fallen"])
def test_lake_restart(function_tmpdir, targets, case):
    periods = lake_cycles["rise_fall"]
    # split while the lake is dry, or after it has refilled to 2,000 of the
    # 10,000 m3 it held and fallen to 1,000 m3
    split = {"dry": 2, "fallen": 4}[case]

    def series(ws):
        return feature_series(ws, "gwf.lak.bud", "gwt.lkt.bud", "gwt.lkt.conc", True)

    def start(first):
        # the lake bottom is at 5 m and its area is 10,000 m2
        vol, c, _ = (a[-1, 0] for a in first)
        return {"stage": 5.0 + vol / 10000.0, "conc": c}

    full, first, second, nsaved, saved = run_restart(
        function_tmpdir, targets["mf6"], lake_model, split, periods, series, start
    )
    assert nsaved > 1, "the STRANDED_STATE file was saved at only one time step"
    held = first[2][-1, 0]
    assert held > 0.0, "the lake holds no mass at the restart"
    assert np.isclose(saved["DATA-STRAND-MASS"][0], held), (
        f"saved held mass {saved['DATA-STRAND-MASS'][0]} != {held}"
    )
    assert np.isclose(saved["DATA-STRAND-VOL"][0], 10000.0), f"saved {saved}"
    vmax = {"dry": 0.0, "fallen": 2000.0}[case]
    assert np.isclose(saved["DATA-LARGEST-VOL"][0], vmax), f"saved {saved}"
    assert_restart_matches(full, second)


def test_reach_restart(function_tmpdir, targets):
    # split while the reaches are dry
    split = 2

    def series(ws):
        return feature_series(ws, "gwf.sfr.bud", "gwt.sft.bud", "gwt.sft.conc", True)

    def start(first):
        return {"conc": first[1][-1]}

    full, first, second, nsaved, saved = run_restart(
        function_tmpdir,
        targets["mf6"],
        reach_model,
        split,
        reach_periods,
        series,
        start,
    )
    assert nsaved > 1, "the STRANDED_STATE file was saved at only one time step"
    assert np.all(first[0][-1] == 0.0), "the reaches are not dry at the restart"
    assert np.all(first[2][-1] > 0.0), "the reaches hold no mass at the restart"
    assert np.allclose(saved["DATA-STRAND-MASS"], first[2][-1]), f"saved {saved}"
    assert_restart_matches(full, second)


state_errors = {
    "missing": (
        {"DATA-STRAND-MASS": 1.0, "DATA-STRAND-VOL": 1.0},
        1,
        True,
        "record DATA-LARGEST-VOL was not found",
    ),
    "count": (
        dict.fromkeys(STATE_RECORDS, 1.0),
        2,
        True,
        "does not have one value for each of the 1 features",
    ),
    "legacy": (
        dict.fromkeys(STATE_RECORDS, 1.0),
        1,
        False,
        "STRANDED_STATE FILEOUT or FILEIN requires stranded mass",
    ),
}


@pytest.mark.parametrize("case", list(state_errors))
def test_state_errors(function_tmpdir, targets, case):
    state, nfeatures, strand, message = state_errors[case]

    def build(test):
        write_state(test.workspace / "gwt.state.in", state, nfeatures)
        kwargs = {"stranded_state_fileinrecord": [("gwt.state.in",)]}
        if strand:
            kwargs["observations"] = None
        return lake_model(test.workspace, strand, lkt_kwargs=kwargs)

    def check(test):
        text = " ".join((test.workspace / "mfsim.lst").read_text().split())
        assert message in text, f"no error containing: {message}"

    TestFramework(
        name="lake",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
        xfail=True,
    ).run()


def test_lake_tolerance(function_tmpdir, targets):
    def build(test):
        return lake_model(test.workspace, lkt_kwargs={"stranded_tolerance": -1.0})

    def check(test):
        text = " ".join((test.workspace / "mfsim.lst").read_text().split())
        assert "STRANDED_TOLERANCE" in text, "no STRANDED_TOLERANCE error"

    TestFramework(
        name="lake",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
        xfail=True,
    ).run()
