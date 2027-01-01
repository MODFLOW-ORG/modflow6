"""
Regression tests for SWI input checks and for SWI combined with other GWF
features.

swi-tvs
  transient single-fluid strip whose STO has a TVS file that changes SY in
  the second stress period; the run must finish and conserve mass, which
  checks that SWI sets the previous-period SS and SY values before it uses
  them.
swi-tr2ss
  transient period followed by a steady-state period; the SWI storage flow
  (STORAGE(SWI) budget entry) must be zero in the steady-state period
  rather than repeat the last transient value.
swi-tvg-start
  saltwater head supplied through TVG at a value consistent with the
  starting freshwater head; the interface does not move, so the SWI storage
  flow must be zero from the first time step. This checks that the first TVG
  value is used as the initial saltwater head.
swi-picard
  SWI without Newton in a fully fresh confined strip; the interface is below
  the cells, so the flow must equal the flow without SWI.
swi-xt3d, swi-hfb
  SWI with a package it does not support; the run must stop with an error.
swi2f-grid, swi2f-sy
  two-fluid models whose grids (cell bottoms) or specific yields differ; the
  run must stop with an error.
swi2f-tvg
  two-fluid freshwater model with a TVG file for the saltwater head, which is
  simulated in two-fluid mode; the run must stop with an error.
swi-perched
  SWI with the PERCHED option of NPF, which SWI does not apply; the run must
  stop with an error.
swi2f-varcv
  two-fluid models with the VARIABLECV option of NPF, which the two-fluid
  vertical conductance does not apply; the run must stop with an error.
swi2f-tvs
  two-fluid models whose TVS input changes SY in the saltwater model only, in
  the second stress period; the run must stop with an error then.
swi2f-mover
  two-fluid models with the ZERO_ZONE_THICKNESS option and a saltwater well,
  without AUTO_FLOW_REDUCE, that uses the MOVER option; the run must stop
  with an error.
swi-highsat
  SWI with the HIGHEST_CELL_SATURATION option of NPF, which SWI does not
  apply; the run must stop with an error.
swi2f-nosto, swi2f-steady
  two-fluid models with storage in only one of them, because the other has no
  STO Package or is steady state in the second stress period; the run must
  stop with an error.
swi2f-idomain
  two-fluid models with the same number of cells and the same connections,
  but with different cells removed by IDOMAIN; the run must stop with an error.
swi2f-same
  an SWI-SWI Exchange that names the same model twice; the run must stop with
  an error.
swi2f-maw
  two-fluid models with the ZERO_ZONE_THICKNESS option and a MAW Package in the
  saltwater model; the run must stop with an error.
swi2f-hsalt
  two-fluid freshwater model with the SALTWATER_HEAD option; the run must stop
  with an error.
swi2f-newton
  two-fluid models with Newton in only one of them; the run must stop with an
  error.
swi-csub
  SWI with the CSUB Package, which it does not support; the run must stop with
  an error.
swi-maw
  SWI with a MAW Package; the run must finish and give a warning, because the
  position of the interface is not checked.
swi-ss-nosy
  steady-state model with a STO Package and no specific yield; the run must
  finish, because specific yield is used only in transient stress periods.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = [
    "swi-tvs",
    "swi-tr2ss",
    "swi-tvg-start",
    "swi-picard",
    "swi-xt3d",
    "swi-hfb",
    "swi2f-grid",
    "swi2f-sy",
    "swi2f-tvg",
    "swi-perched",
    "swi2f-varcv",
    "swi2f-tvs",
    "swi2f-mover",
    "swi-highsat",
    "swi2f-nosto",
    "swi2f-steady",
    "swi2f-idomain",
    "swi2f-same",
    "swi2f-maw",
    "swi2f-hsalt",
    "swi2f-newton",
    "swi-csub",
    "swi-maw",
    "swi-ss-nosy",
]
xfail = [
    False,
    False,
    False,
    False,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    True,
    False,
    False,
]
errors = {
    "swi-xt3d": "cannot be used with XT3D",
    "swi-hfb": "cannot be used with the HFB Package",
    "swi2f-grid": "cell bottoms, and cell areas",
    "swi2f-sy": "Specific yield (SY) must be the same",
    "swi2f-tvg": "A TVG file supplies SALTWATER_HEAD",
    "swi-perched": "cannot be used with the PERCHED",
    "swi2f-varcv": "VARIABLECV option of the NPF Package",
    "swi2f-tvs": "including any changes made by TVS",
    "swi2f-mover": "The MOVER option of package WEL cannot be used",
    "swi-highsat": "HIGHEST_CELL_SATURATION option of the NPF Package",
    "swi2f-nosto": "differ in stress period 1",
    "swi2f-steady": "differ in stress period 2",
    "swi2f-idomain": "do not have the same grid",
    "swi2f-same": "must be different models",
    "swi2f-maw": "is an advanced stress package",
    "swi2f-hsalt": "The SALTWATER_HEAD option is specified",
    "swi2f-newton": "only one of the freshwater and saltwater GWF models",
    "swi-csub": "cannot be used with the CSUB Package",
}

alphaf = 40.0
alphas = 41.0
name = "swi"


def get_ims(sim):
    return flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        outer_maximum=200,
        inner_maximum=300,
        outer_dvclose=1.0e-8,
        inner_dvclose=1.0e-9,
        linear_acceleration="bicgstab",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.5,
        backtracking_residual_limit=0.002,
    )


def get_oc(gwf, mname):
    return flopy.mf6.ModflowGwfoc(
        gwf,
        budgetcsv_filerecord=f"{mname}.bud.csv",
    )


def build_island(ws, case):
    """One-layer strip: recharged land cells draining to seafloor GHB cells."""
    if case == "swi-tr2ss":
        perioddata = [(10.0, 5, 1.0), (1.0, 5, 1.0)]
    else:
        perioddata = [(10.0, 5, 1.0), (10.0, 5, 1.0)]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=perioddata)
    get_ims(sim)
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, save_flows=True, newtonoptions="newton"
    )
    top = np.array(5 * [10.0] + [-20.0, -40.0, -60.0, -80.0, -100.0])
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=10, delr=100.0, delc=1.0, top=top, botm=-150.0
    )
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    if case == "swi-tr2ss":
        sto = flopy.mf6.ModflowGwfsto(
            gwf,
            iconvert=1,
            ss=1.0e-5,
            sy=0.2,
            transient={0: True},
            steady_state={1: True},
        )
    else:
        sto = flopy.mf6.ModflowGwfsto(
            gwf, iconvert=1, ss=1.0e-5, sy=0.2, transient={0: True}
        )
    if case == "swi-tvs":
        flopy.mf6.ModflowUtltvs(
            sto, perioddata={1: [((0, 0, j), "SY", 0.25) for j in range(5)]}
        )
    flopy.mf6.ModflowGwfswi(gwf, zeta_filerecord=f"{name}.zta")
    ghb = [[(0, 0, j), -top[j] / alphaf, 100.0] for j in (5, 6, 7)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=np.array(5 * [0.001] + 5 * [0.0]))
    get_oc(gwf, name)
    return sim


def build_strip(ws, case):
    """Confined five-cell strip between two CHD cells."""
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name="mf6")
    if case == "swi-tvg-start":
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 5, 1.0)])
    else:
        flopy.mf6.ModflowTdis(sim)
    get_ims(sim)
    # PERCHED is not allowed with Newton, so that case uses Picard
    newton = None if case in ("swi-picard", "swi-perched") else "newton"
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, save_flows=True, newtonoptions=newton
    )
    if case == "swi-tvg-start":
        # interface -40*1 + 41*0.5 = -19.5 lies inside the cells
        top, botm, h1, h2 = -10.0, -100.0, 1.0, 1.0
    else:
        # the interface (below -20) lies below the cells
        top, botm, h1, h2 = 0.0, -10.0, 1.0, 0.5
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=5, delr=100.0, delc=1.0, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=h1)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=0,
        k=10.0,
        xt3doptions=(case == "swi-xt3d"),
        perched=(case == "swi-perched"),
        highest_cell_saturation=(case == "swi-highsat"),
    )
    if case == "swi-tvg-start":
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, sy=0.2, transient={0: True})
        swi = flopy.mf6.ModflowGwfswi(
            gwf, zeta_filerecord=f"{name}.zta", tvg6_filerecord=f"{name}.swi.tvg"
        )
        swi.tvg.initialize(
            auxiliary=["saltwater_head"], aux={0: [np.full((1, 1, 5), 0.5)]}
        )
    else:
        flopy.mf6.ModflowGwfswi(gwf)
    if case == "swi-ss-nosy":
        flopy.mf6.ModflowGwfsto(
            gwf, iconvert=0, ss=1.0e-5, sy=0.0, steady_state={0: True}
        )
    if case == "swi-csub":
        # CSUB replaces the specific storage of the STO Package
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.2, transient={0: True})
        flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=0, cg_ske_cr=1.0e-5, sgm=1.7, sgs=2.0)
    if case == "swi-maw":
        flopy.mf6.ModflowGwfmaw(
            gwf,
            packagedata=[[0, 0.1, -10.0, 1.0, "THIEM", 1]],
            connectiondata=[[0, 0, (0, 0, 2), 0.0, -10.0, 0.0, 0.0]],
            perioddata=[[0, "RATE", -0.01]],
        )
    if case == "swi-hfb":
        flopy.mf6.ModflowGwfhfb(
            gwf, stress_period_data=[[(0, 0, 1), (0, 0, 2), 1.0e-3]]
        )
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), h1], [(0, 0, 4), h2]])
    get_oc(gwf, name)
    return sim


def build_two_fluid(ws, case):
    """Two-fluid strip whose saltwater model differs from the freshwater one."""
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=2 * [(10.0, 5, 1.0)])
    ims = get_ims(sim)
    models = []
    for mname in ("freshwater", "saltwater"):
        is_salt = mname == "saltwater"
        # VARIABLECV is not allowed with Newton, so that case uses Picard
        newton = None if case == "swi2f-varcv" else "newton"
        if case == "swi2f-newton" and is_salt:
            newton = None
        gwf = flopy.mf6.ModflowGwf(
            sim, modelname=mname, save_flows=True, newtonoptions=newton
        )
        botm = -81.0 if (is_salt and case == "swi2f-grid") else -80.0
        idomain = np.ones((1, 1, 5), dtype=int)
        if case == "swi2f-idomain":
            idomain[0, 0, -1 if is_salt else 0] = 0
        flopy.mf6.ModflowGwfdis(
            gwf,
            nlay=1,
            nrow=1,
            ncol=5,
            delr=100.0,
            delc=1.0,
            top=10.0,
            botm=botm,
            idomain=idomain,
        )
        flopy.mf6.ModflowGwfic(gwf, strt=0.0 if is_salt else 0.001)
        flopy.mf6.ModflowGwfnpf(
            gwf,
            icelltype=1,
            k=10.0,
            cvoptions=[(True,)] if case == "swi2f-varcv" else None,
        )
        sy = 0.25 if (is_salt and case == "swi2f-sy") else 0.2
        if not (case == "swi2f-nosto" and not is_salt):
            steady = {1: True} if (is_salt and case == "swi2f-steady") else None
            sto = flopy.mf6.ModflowGwfsto(
                gwf,
                iconvert=1,
                ss=0.0,
                sy=sy,
                transient={0: True},
                steady_state=steady,
            )
        if case == "swi2f-tvs" and is_salt:
            flopy.mf6.ModflowUtltvs(
                sto, perioddata={1: [((0, 0, j), "SY", 0.25) for j in range(5)]}
            )
        if case == "swi2f-tvg" and not is_salt:
            swi = flopy.mf6.ModflowGwfswi(gwf, tvg6_filerecord=f"{mname}.swi.tvg")
            swi.tvg.initialize(
                auxiliary=["saltwater_head"], aux={0: [np.full((1, 1, 5), 0.0)]}
            )
        elif case == "swi2f-hsalt" and not is_salt:
            flopy.mf6.ModflowGwfswi(gwf, saltwater_head=1.0)
        else:
            flopy.mf6.ModflowGwfswi(gwf)
        chd = [[(0, 0, 0), 0.0], [(0, 0, 4), 0.0]]
        if case == "swi2f-idomain":
            chd = [[(0, 0, 2), 0.0]]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
        if case == "swi2f-maw" and is_salt:
            flopy.mf6.ModflowGwfmaw(
                gwf,
                packagedata=[[0, 0.1, -80.0, 0.0, "THIEM", 1]],
                connectiondata=[[0, 0, (0, 0, 2), 0.0, -80.0, 0.0, 0.0]],
                perioddata=[[0, "RATE", -1.0]],
            )
        if case == "swi2f-mover" and is_salt:
            flopy.mf6.ModflowGwfwel(
                gwf, mover=True, pname="wel", stress_period_data=[[(0, 0, 2), -1.0]]
            )
            flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=1, packages=[["wel"]])
        get_oc(gwf, mname)
        models.append(gwf)
    flopy.mf6.ModflowSwiswi(
        sim,
        exgtype="SWI6-SWI6",
        exgmnamea="freshwater",
        exgmnameb="freshwater" if case == "swi2f-same" else "saltwater",
        zero_zone_thickness=(case in ("swi2f-mover", "swi2f-maw")),
    )
    sim.register_ims_package(ims, [m.name for m in models])
    return sim


def build_models(idx, test):
    case = cases[idx]
    if case in ("swi-tvs", "swi-tr2ss"):
        sim = build_island(test.workspace, case)
    elif case.startswith("swi2f"):
        sim = build_two_fluid(test.workspace, case)
    else:
        sim = build_strip(test.workspace, case)
    return sim, None


def check_output(idx, test):
    case = cases[idx]
    ws = test.workspace
    if xfail[idx]:
        lst = " ".join((ws / "mfsim.lst").read_text().split())
        assert errors[case] in lst, f"expected error '{errors[case]}' not found"
        return

    df = pd.read_csv(ws / f"{name}.bud.csv")
    imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
    peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
    assert imbalance < 1.0e-8 + 1.0e-6 * peak, f"budget imbalance {imbalance:.3e}"

    if case == "swi-tr2ss":
        steady = df.iloc[5:]
        swi = steady["STORAGE(SWI)_IN"] + steady["STORAGE(SWI)_OUT"]
        assert np.allclose(swi, 0.0), f"SWI storage in steady state: {swi.values}"
        transient = df.iloc[:5]
        assert (transient["STORAGE(SWI)_IN"] > 0.0).all(), "no transient storage"

    elif case == "swi-tvg-start":
        swi = df["STORAGE(SWI)_IN"] + df["STORAGE(SWI)_OUT"]
        assert np.allclose(swi, 0.0, atol=1.0e-10), (
            f"SWI storage with a consistent starting head: {swi.values}"
        )

    elif case == "swi-maw":
        lst = " ".join((ws / "mfsim.lst").read_text().split())
        assert "does not account for the position of the interface" in lst

    elif case in ("swi-picard", "swi-ss-nosy"):
        # confined, fully fresh: Darcy flow K*A*dh/L along four 100-m spans
        qexact = 10.0 * 10.0 * 1.0 * 0.5 / 400.0
        qchd = df["CHD(CHD_0)_IN"].iloc[-1]
        assert abs(qchd - qexact) < 1.0e-6, f"flow {qchd} differs from {qexact}"


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=xfail[idx],
    )
    test.run()
