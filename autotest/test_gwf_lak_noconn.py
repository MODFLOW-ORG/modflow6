"""LAK lakes with no GWF connections (NLAKECONN = 0).

A lake with no connections to the aquifer (e.g. a reservoir) is supported
if it has a lake table, which defines its bottom, top, volume and surface
area. Its stage is determined by its own budget: inflows, outlets,
rainfall, evaporation, withdrawal and storage.

- lak-noconn: lake 1 is connected to the aquifer and drains through a
  SPECIFIED outlet into lake 2, which has no connections. Lake 2 also
  receives rainfall over the table surface area.
- lak-noconn-imp: as above, with the IMPLICIT formulation.
- lak-noconn-only: the only lake has no connections, so there is no
  CONNECTIONDATA block; it is filled by a specified inflow and rainfall.
- lak-noconn-only-imp: as above, with the IMPLICIT formulation.
- lak-noconn-empty: as lak-noconn-only, with an empty CONNECTIONDATA block.
- lak-noconn-lkt: as lak-noconn-only, with LKT transport. The inflow has a
  concentration and rainfall has none, so the lake concentration at the end
  of each time step follows from its mass balance.

Lake 2's table has a constant surface area, so its volume is linear in
stage and its stage at the end of each time step can be computed exactly
from the cumulative inflow.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "lak-noconn",
    "lak-noconn-imp",
    "lak-noconn-only",
    "lak-noconn-only-imp",
    "lak-noconn-empty",
    "lak-noconn-lkt",
]

nper = 1
nstp = 5
perlen = 5.0
area = 1000.0  # table surface area of the unconnected lake
strt = 1.0  # starting stage of the unconnected lake
qin = 100.0  # outlet or external inflow to the unconnected lake
rain = 0.01  # rainfall rate on the unconnected lake
cstrt = 10.0  # starting concentration of the unconnected lake
cin = 50.0  # concentration of the external inflow


def build_models(idx, test):
    name = cases[idx]
    implicit = "imp" in name
    only = name not in cases[:2]
    empty = "empty" in name
    transport = "lkt" in name

    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name="mf6", sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(perlen, nstp, 1.0)])
    flopy.mf6.ModflowIms(
        sim,
        print_option="SUMMARY",
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=3, delr=100.0, delc=100.0, top=10.0, botm=[0.0]
    )
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, sy=0.1, ss=1e-5, iconvert=1, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(
        gwf,
        auxiliary=["concentration"],
        stress_period_data=[[(0, 0, 0), 5.0, 0.0], [(0, 0, 2), 5.0, 0.0]],
        pname="chd-1",
    )

    tab_fname = f"{name}.laktab"
    if only:
        # one lake, no connections, no CONNECTIONDATA block
        ilak = 0
        packagedata = [(0, strt, 0)]
        connectiondata = None
        noutlets = 0
        outlets = None
        perioddata = [
            (0, "status", "active"),
            (0, "inflow", qin),
            (0, "rainfall", rain),
        ]
    else:
        # lake 1 (connected) drains to lake 2 (unconnected)
        ilak = 1
        packagedata = [(0, 11.0, 1), (1, strt, 0)]
        connectiondata = [(0, 0, (0, 0, 1), "vertical", 0.1, 0.0, 0.0, 0.0, 0.0)]
        noutlets = 1
        outlets = [(0, 0, 1, "specified", 0.0, 0.0, 0.0, 0.0)]
        perioddata = [
            (0, "status", "active"),
            (1, "status", "active"),
            (0, "inflow", 500.0),
            (0, "rate", -qin),
            (1, "rainfall", rain),
        ]

    lak = flopy.mf6.ModflowGwflak(
        gwf,
        implicit=implicit,
        print_stage=True,
        print_flows=True,
        save_flows=True,
        nlakes=len(packagedata),
        noutlets=noutlets,
        ntables=1,
        tables=[(ilak, tab_fname)],
        packagedata=packagedata,
        connectiondata=connectiondata,
        outlets=outlets,
        perioddata=perioddata,
        budget_filerecord=f"{name}.lak.cbc",
        pname="lak-1",
    )
    stages = np.linspace(0.0, 10.0, 11)
    flopy.mf6.ModflowUtllaktab(
        gwf,
        nrow=len(stages),
        ncol=3,
        table=[(s, area * s, area) for s in stages],
        filename=tab_fname,
        parent_file=lak,
    )
    lak.obs.initialize(
        filename=f"{name}.lak.obs",
        digits=15,
        continuous={
            f"{name}.lak.obs.csv": [
                ("stage", "stage", (ilak,)),
                ("volume", "volume", (ilak,)),
                ("rain", "rainfall", (ilak,)),
                ("storage", "storage", (ilak,)),
            ]
        },
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{name}.cbc",
        head_filerecord=f"{name}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )

    if transport:
        build_transport(sim, ilak)

    if empty:
        # flopy writes no CONNECTIONDATA block if there is no data, so write
        # an empty one into the file. The framework is told not to overwrite
        # input files, so the edit is kept.
        sim.write_simulation(silent=True)
        lak_file = test.workspace / "gwf.lak"
        text = lak_file.read_text()
        assert "BEGIN connectiondata" not in text
        text = text.replace(
            "BEGIN tables", "BEGIN connectiondata\nEND connectiondata\n\nBEGIN tables"
        )
        lak_file.write_text(text)

    return sim


def build_transport(sim, ilak):
    gwtname = "gwt"
    gwt = flopy.mf6.ModflowGwt(sim, modelname=gwtname, save_flows=True)
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="SUMMARY",
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        linear_acceleration="BICGSTAB",
        filename=f"{gwtname}.ims",
    )
    sim.register_ims_package(ims, [gwtname])
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=1, nrow=1, ncol=3, delr=100.0, delc=100.0, top=10.0, botm=[0.0]
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("chd-1", "AUX", "CONCENTRATION")])
    lkt = flopy.mf6.ModflowGwtlkt(
        gwt,
        save_flows=True,
        print_concentration=True,
        print_flows=True,
        budget_filerecord=f"{gwtname}.lkt.cbc",
        packagedata=[(ilak, cstrt)],
        lakeperioddata=[(ilak, "STATUS", "ACTIVE"), (ilak, "EXT-INFLOW", cin)],
        flow_package_name="lak-1",
        pname="lkt-1",
    )
    lkt.obs.initialize(
        filename=f"{gwtname}.lkt.obs",
        digits=15,
        continuous={
            f"{gwtname}.lkt.obs.csv": [
                ("conc", "concentration", (ilak,)),
                ("inflow", "ext-inflow", (ilak,)),
            ]
        },
    )
    flopy.mf6.ModflowGwtoc(
        gwt,
        budget_filerecord=f"{gwtname}.cbc",
        concentration_filerecord=f"{gwtname}.ucn",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowGwfgwt(
        sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=gwtname
    )


def check_output(idx, test):
    name = cases[idx]
    obs = np.genfromtxt(
        test.workspace / f"{name}.lak.obs.csv", delimiter=",", names=True
    )
    dt = perlen / nstp
    t = dt * np.arange(1, nstp + 1)
    expected_vol = area * strt + (qin + rain * area) * t
    expected_stage = expected_vol / area
    assert np.allclose(obs["time"], t)
    assert np.allclose(obs["VOLUME"], expected_vol, atol=1e-6), (
        obs["VOLUME"],
        expected_vol,
    )
    assert np.allclose(obs["STAGE"], expected_stage, atol=1e-9), (
        obs["STAGE"],
        expected_stage,
    )
    # rainfall is applied over the table surface area
    assert np.allclose(obs["RAIN"], rain * area)
    # storage takes up all of the inflow (negative = into storage)
    assert np.allclose(obs["STORAGE"], -(qin + rain * area), atol=1e-6)

    if "lkt" in name:
        # the lake mass gains only the inflow mass; rainfall has no concentration
        obs = np.genfromtxt(
            test.workspace / "gwt.lkt.obs.csv", delimiter=",", names=True
        )
        expected_mass = area * strt * cstrt + qin * cin * t
        expected_conc = expected_mass / expected_vol
        assert np.allclose(obs["CONC"], expected_conc, atol=1e-9), (
            obs["CONC"],
            expected_conc,
        )
        assert np.allclose(obs["INFLOW"], qin * cin)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        overwrite=False,
    )
    test.run()
