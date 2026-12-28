"""
Test the LAK RAINFALL_RUNOFF_FACTOR setting.

With a factor C_r, LAK adds runoff of RAINFALL (P) from the exposed part of
the maximum lake area to the RUNOFF term:

    Q_rr = C_r * P * max(0, A_max - A(s))

where A(s) is the lake surface area at stage s and A_max is the surface area
above the top of the lake (the sum of the vertical connection areas, or the
last surface area of a lake table). Because

    P * A(s) + Q_rr = P * (1 - C_r) * A(s) + P * C_r * A_max,

the same lake water balance is obtained without the setting from RAINFALL =
P * (1 - C_r) and RUNOFF = P * C_r * A_max (the "workaround"). With a
rainfall concentration c_r and a runoff concentration c_w, the same solute
loading is obtained from a workaround rainfall concentration of
(c_r - C_r * c_w) / (1 - C_r).

Each simulation holds two independent GWF models with the same stepped lake
basin, which starts dry: "nat" uses RAINFALL_RUNOFF_FACTOR and "wka" uses the
workaround. Both also have a specified RUNOFF. A GWT model with LKT is coupled
to each. The cases use the default and the IMPLICIT formulations, and a lake
table whose maximum area differs from the sum of the vertical connection
areas.

The checks are that the two models give the same stage, rainfall plus runoff,
and lake concentration; that the rainfall-runoff observation equals
C_r * P * (A_max - A(s)), with A(s) from the rainfall observation; and that
the runoff observation is the specified runoff plus the rainfall runoff.
"""

import flopy
import numpy as np
import pytest
from flopy.discretization import StructuredGrid
from flopy.mf6.utils import get_lak_connections
from framework import TestFramework

cases = ["lakrro-leg", "lakrro-imp", "lakrro-tab"]

# grid: a stepped basin of inactive lake cells
nlay, nrow, ncol = 4, 9, 9
delr = delc = 100.0
top = 30.0
botm = [25.0, 20.0, 15.0, 0.0]
lake_map = np.full((nlay, nrow, ncol), -1, dtype=int)
lake_map[0, 2:7, 2:7] = 0  # bench at 25 m
lake_map[1, 3:6, 3:6] = 0  # bench at 20 m
lake_map[2, 4, 4] = 0  # lake bottom at 15 m
lakebot = 15.0

# stresses
precip = 0.002  # RAINFALL (m/d)
evap = 0.001
cr = 0.4  # rainfall runoff factor
runoff0 = 50.0  # specified runoff (m3/d)
c_rain, c_runoff = 0.0, 1.0

# lake table: area increases linearly from 0 at the lake bottom to
# tab_amax at 30 m, which differs from the vertical connection area
tab_amax = 3.0e5
tab_stage = np.linspace(lakebot, 30.0, 16)
tab_slope = tab_amax / (30.0 - lakebot)
tab_sarea = tab_slope * (tab_stage - lakebot)
tab_volume = 0.5 * tab_slope * (tab_stage - lakebot) ** 2

nper, perlen, nstp = 1, 3650.0, 20


def lake_connections():
    grid = StructuredGrid(
        delc=np.full(nrow, delc),
        delr=np.full(ncol, delr),
        top=np.full((nrow, ncol), top),
        botm=np.array([np.full((nrow, ncol), b) for b in botm]),
    )
    idomain, pakdata, conn = get_lak_connections(
        grid,
        lake_map,
        idomain=np.ones((nlay, nrow, ncol), dtype=int),
        bedleak=0.01,
    )
    nvert = sum(1 for c in conn if c[3] == "vertical")
    return idomain, pakdata[0], conn, nvert * delr * delc


def build_gwf(sim, mname, native, implicit, table, idomain, nconn, conn, amax):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=mname, newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
        idomain=idomain,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0, k33=0.1)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
    chd = [
        [(nlay - 1, i, j), 12.0]
        for i in range(nrow)
        for j in range(ncol)
        if i in (0, nrow - 1) or j in (0, ncol - 1)
    ]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    if native:
        perioddata = [
            [0, "rainfall", precip],
            [0, "runoff", runoff0],
            [0, "rainfall_runoff_factor", cr],
        ]
    else:
        perioddata = [
            [0, "rainfall", precip * (1.0 - cr)],
            [0, "runoff", runoff0 + precip * cr * amax],
        ]
    perioddata.append([0, "evaporation", evap])

    kwargs = {}
    if table:
        kwargs = {"ntables": 1, "tables": [[0, f"{mname}.tab"]]}
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        pname="lak-1",
        surfdep=0.1,
        nlakes=1,
        packagedata=[[0, lakebot, nconn]],
        connectiondata=conn,
        perioddata={0: perioddata},
        filename=f"{mname}.lak",
        **kwargs,
    )
    if implicit:
        lak.implicit = True
    if table:
        flopy.mf6.ModflowUtllaktab(
            gwf,
            nrow=len(tab_stage),
            ncol=3,
            table=list(zip(tab_stage, tab_volume, tab_sarea)),
            filename=f"{mname}.tab",
            parent_file=lak,
        )
    obs = [
        ("stage", "stage", 1),
        ("rainfall", "rainfall", 1),
        ("runoff", "runoff", 1),
    ]
    if native:
        obs.append(("rroff", "rainfall-runoff", 1))
    lak.obs.initialize(
        filename=f"{mname}.lak.obs",
        continuous={(f"{mname}.lak.bsv", "binary"): obs},
    )
    flopy.mf6.ModflowGwfoc(gwf)
    return gwf


def build_gwt(sim, mname, gwfname, crain, idomain):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=mname)
    flopy.mf6.ModflowGwtdis(
        gwt,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
        idomain=idomain,
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.2)
    flopy.mf6.ModflowGwtssm(gwt)
    lkt = flopy.mf6.ModflowGwtlkt(
        gwt,
        flow_package_name="lak-1",
        packagedata=[[0, 0.0]],
        lakeperioddata={0: [[0, "rainfall", crain], [0, "runoff", c_runoff]]},
        filename=f"{mname}.lkt",
    )
    lkt.obs.initialize(
        filename=f"{mname}.lkt.obs",
        continuous={(f"{mname}.lkt.bsv", "binary"): [("conc", "concentration", 1)]},
    )
    flopy.mf6.ModflowGwtoc(gwt)
    flopy.mf6.ModflowGwfgwt(
        sim,
        exgtype="GWF6-GWT6",
        exgmnamea=gwfname,
        exgmnameb=mname,
        filename=f"{gwfname}.gwfgwt",
    )
    return gwt


def build_models(idx, test):
    name = cases[idx]
    implicit = name.endswith("imp")
    table = name.endswith("tab")
    idomain, nconn, conn, conn_amax = lake_connections()
    amax = tab_amax if table else conn_amax

    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(perlen, nstp, 1.0)])
    imsgwf = flopy.mf6.ModflowIms(
        sim,
        complexity="complex",
        outer_dvclose=1e-8,
        outer_maximum=200,
        inner_maximum=300,
        inner_dvclose=1e-10,
        linear_acceleration="bicgstab",
        filename=f"{name}.gwf.ims",
    )
    imsgwt = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-10,
        inner_dvclose=1e-12,
        linear_acceleration="bicgstab",
        filename=f"{name}.gwt.ims",
    )
    for native, gname, tname in ((True, "nat", "tnat"), (False, "wka", "twka")):
        build_gwf(sim, gname, native, implicit, table, idomain, nconn, conn, amax)
        crain = c_rain if native else (c_rain - cr * c_runoff) / (1.0 - cr)
        build_gwt(sim, tname, gname, crain, idomain)
    sim.register_ims_package(imsgwf, ["nat", "wka"])
    sim.register_ims_package(imsgwt, ["tnat", "twka"])
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    table = name.endswith("tab")
    ws = test.workspace
    _, _, _, conn_amax = lake_connections()
    amax = tab_amax if table else conn_amax

    nat = flopy.utils.Mf6Obs(ws / "nat.lak.bsv", isBinary=True).get_data()
    wka = flopy.utils.Mf6Obs(ws / "wka.lak.bsv", isBinary=True).get_data()
    conc_nat = flopy.utils.Mf6Obs(ws / "tnat.lkt.bsv", isBinary=True).get_data()
    conc_wka = flopy.utils.Mf6Obs(ws / "twka.lkt.bsv", isBinary=True).get_data()

    # the lake starts dry and grows, so the exposed area changes by a large
    # fraction of the maximum area during the simulation
    area = nat["RAINFALL"] / precip
    assert area.max() - area.min() > 0.2 * amax, (
        f"{name}: lake area range {area.min()}-{area.max()} too small"
    )

    # rainfall runoff from the exposed part of the maximum lake area
    expected = cr * precip * np.maximum(0.0, amax - area)
    assert np.allclose(nat["RROFF"], expected, rtol=1e-8, atol=1e-8), (
        f"{name}: rainfall-runoff obs {nat['RROFF']} != {expected}"
    )

    # the runoff observation includes the specified runoff
    assert np.allclose(nat["RUNOFF"], runoff0 + nat["RROFF"], rtol=1e-10), (
        f"{name}: runoff obs is not specified runoff plus rainfall runoff"
    )

    # same lake water balance as the workaround
    assert np.allclose(nat["STAGE"], wka["STAGE"], rtol=0.0, atol=1e-5), (
        f"{name}: stage {nat['STAGE']} != workaround {wka['STAGE']}"
    )
    qnat = nat["RAINFALL"] + nat["RUNOFF"]
    qwka = wka["RAINFALL"] + wka["RUNOFF"]
    assert np.allclose(qnat, qwka, rtol=1e-5), (
        f"{name}: rainfall plus runoff {qnat} != workaround {qwka}"
    )

    # same solute loading as the workaround with the effective rainfall
    # concentration
    assert np.allclose(conc_nat["CONC"], conc_wka["CONC"], rtol=0.0, atol=1e-5), (
        f"{name}: lake concentration {conc_nat['CONC']} != "
        f"workaround {conc_wka['CONC']}"
    )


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
