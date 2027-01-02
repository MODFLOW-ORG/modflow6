"""
Specific storage (Ss) in the saltwater model of a two-fluid SWI simulation.

A three-layer cross section with a sea boundary at the right end. Recharge
builds a freshwater lens, so the interface moves during the run, and the
specific storage is large enough to matter next to the specific yield.

swi2f-ss-datum
  all cells confined. The simulation is run as built and again with every
  elevation, starting head and boundary head raised by 100 m. The interface,
  measured from the datum, must be the same in both runs. The saltwater Ss
  storage used to be computed as Ss x (h_old - S^s_new x h_new), so a moving
  interface added storage proportional to the saltwater head and the
  interface depended on the datum (5.7 m difference for this problem).
swi2f-ss-confonly
  convertible cells with SS_CONFINED_ONLY in both models. The saltwater zone
  is always fully saturated, so the saltwater model applies Ss over the whole
  zone and warns that the option has no effect there. The run used to fail
  to converge because Ss switched on only when the saltwater zone filled
  the cell.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = ["swi2f-ss-datum", "swi2f-ss-confonly"]

nlay, ncol = 3, 40
delr = 25.0
alphaf, alphas = 40.0, 41.0
shift = 100.0


def build_sim(ws, case, datum, exe_name="mf6"):
    sim = flopy.mf6.MFSimulation(sim_name="swi", sim_ws=ws, exe_name=exe_name)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(3650.0, 40, 1.0)])
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        outer_maximum=300,
        inner_maximum=300,
        outer_dvclose=1.0e-8,
        inner_dvclose=1.0e-9,
        linear_acceleration="bicgstab",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
    )
    confonly = case == "swi2f-ss-confonly"
    iconvert = 1 if confonly else 0
    botm = [datum - 10.0, datum - 20.0, datum - 30.0]
    for mname in ("freshwater", "saltwater"):
        is_salt = mname == "saltwater"
        gwf = flopy.mf6.ModflowGwf(
            sim, modelname=mname, save_flows=True, newtonoptions="newton"
        )
        flopy.mf6.ModflowGwfdis(
            gwf,
            nlay=nlay,
            nrow=1,
            ncol=ncol,
            delr=delr,
            delc=1.0,
            top=datum,
            botm=botm,
        )
        # interface starts at datum - 10 m, the bottom of the top layer
        flopy.mf6.ModflowGwfic(gwf, strt=datum + (0.0 if is_salt else 0.25))
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0, k33=1.0)
        flopy.mf6.ModflowGwfsto(
            gwf,
            iconvert=iconvert,
            ss=1.0e-4,
            sy=0.2,
            transient=True,
            ss_confined_only=confonly,
        )
        flopy.mf6.ModflowGwfswi(gwf)
        ghb = [[k, 0, ncol - 1, datum, 100.0] for k in range(nlay)]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
        if not is_salt:
            flopy.mf6.ModflowGwfrcha(gwf, recharge=5.0e-4)
        flopy.mf6.ModflowGwfoc(
            gwf,
            head_filerecord=f"{mname}.hds",
            budgetcsv_filerecord=f"{mname}.bud.csv",
            saverecord=[("HEAD", "ALL")],
        )
    flopy.mf6.ModflowSwiswi(
        sim, exgtype="SWI6-SWI6", exgmnamea="freshwater", exgmnameb="saltwater"
    )
    sim.register_ims_package(ims, ["freshwater", "saltwater"])
    return sim


def build_models(idx, test):
    return build_sim(test.workspace, cases[idx], 0.0), None


def zeta_from_datum(ws, datum):
    hf = flopy.utils.HeadFile(ws / "freshwater.hds")
    hs = flopy.utils.HeadFile(ws / "saltwater.hds")
    return np.array(
        [
            -alphaf * hf.get_data(totim=t) + alphas * hs.get_data(totim=t) - datum
            for t in hf.times
        ]
    )


def check_budgets(ws):
    for mname in ("freshwater", "saltwater"):
        df = pd.read_csv(ws / f"{mname}.bud.csv")
        imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
        peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
        assert imbalance < 1.0e-6 * peak, f"{mname} budget imbalance {imbalance:.3e}"


def check_output(idx, test):
    case = cases[idx]
    ws = test.workspace
    check_budgets(ws)
    zeta = zeta_from_datum(ws, 0.0)
    # the lens grows, so the interface must move
    assert np.abs(zeta[-1] - zeta[0]).max() > 1.0, "interface did not move"

    if case == "swi2f-ss-datum":
        ws2 = ws / "shifted"
        sim = build_sim(ws2, case, shift, exe_name=test.targets["mf6"])
        sim.write_simulation(silent=True)
        success, _ = sim.run_simulation(silent=True)
        assert success, "shifted simulation did not run"
        check_budgets(ws2)
        diff = np.abs(zeta_from_datum(ws2, shift) - zeta).max()
        print(f"max interface difference after a {shift} m datum shift: {diff:.3e}")
        assert diff < 1.0e-4, f"interface depends on the datum ({diff:.3e} m)"

    elif case == "swi2f-ss-confonly":
        lst = (ws / "mfsim.lst").read_text()
        assert "SS_CONFINED_ONLY and ORIGINAL_SPECIFIC_STORAGE have no effect" in (
            " ".join(lst.split())
        ), "expected warning about SS_CONFINED_ONLY in the saltwater model"


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
