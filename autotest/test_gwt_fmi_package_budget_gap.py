"""
A transport model reading flows from files stops with an error if the mover
or an advanced package budget file is missing a time step, even if the GWF
budget file is complete. The flow model is run twice, the second time with
output control skipping a stress period or the end of one.
"""

import flopy
import pytest
from framework import TestFramework

nlay, nrow, ncol = 1, 1, 3
nper = 3
perioddata = [(1.0, 1, 1.0), (1.0, 1, 1.0), (1.0, 3, 1.0)]
SAVE_ALL = [("HEAD", "ALL"), ("BUDGET", "ALL")]
# output control settings which leave a gap
GAPS = {
    "first": {0: [], 1: SAVE_ALL},
    "mid": {0: SAVE_ALL, 1: [], 2: SAVE_ALL},
    "end": {0: SAVE_ALL, 2: [("BUDGET", "STEPS", 1, 2)]},
}
# expected (time step, stress period) in the error message
MISSING = {"first": (1, 1), "mid": (1, 2), "end": (3, 3)}
FILES = ["mvr", "sfr"]
cases = [f"fmi-pkg-gap-{file}-{gap}" for file in FILES for gap in GAPS]


def build_gwf_sim(ws, mf6, saverecord):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, top=0.0, botm=-1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, save_saturation=True, save_specific_discharge=True)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 0), 1.0]], pname="WEL-1")
    flopy.mf6.ModflowGwfdrn(
        gwf,
        stress_period_data=[[(0, 0, ncol - 1), 0.0, 1.0]],
        mover=True,
        pname="DRN-1",
    )
    flopy.mf6.ModflowGwfsfr(
        gwf,
        mover=True,
        budget_filerecord="gwf.sfr.bud",
        nreaches=1,
        packagedata=[(0, (0, 0, 0), 1.0, 1.0, 1.0, 0.0, 0.1, 0.0, 1.0, 0, 1.0, 0)],
        connectiondata=[(0,)],
        perioddata=[(0, "INFLOW", 0.0)],
        pname="SFR-1",
    )
    flopy.mf6.ModflowGwfmvr(
        gwf,
        maxmvr=1,
        maxpackages=2,
        budget_filerecord="gwf.mvr.bud",
        packages=[("DRN-1",), ("SFR-1",)],
        perioddata=[("DRN-1", 0, "SFR-1", 0, "FACTOR", 1.0)],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord=saverecord,
    )
    return sim


def build_gwt_sim(ws, mf6, gwf_ws, mvr_ws, sfr_ws):
    sim = flopy.mf6.MFSimulation(sim_name="gwt", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, top=0.0, botm=-1.0)
    flopy.mf6.ModflowGwtic(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.2)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtsft(gwt, packagedata=[(0, 0.0)], pname="SFR-1")
    flopy.mf6.ModflowGwtmvt(gwt)
    flopy.mf6.ModflowGwtfmi(
        gwt,
        packagedata=[
            ("GWFBUDGET", gwf_ws / "gwf.bud"),
            ("GWFHEAD", gwf_ws / "gwf.hds"),
            ("GWFMOVER", mvr_ws / "gwf.mvr.bud"),
            ("SFR-1", sfr_ws / "gwf.sfr.bud"),
        ],
    )
    return sim


def build_models(idx, test):
    mf6 = test.targets["mf6"]
    file, gap = test.name.split("-")[-2:]
    all_ws, gap_ws = test.workspace / "gwf-all", test.workspace / "gwf-gap"
    return (
        build_gwf_sim(all_ws, mf6, SAVE_ALL),
        build_gwf_sim(gap_ws, mf6, GAPS[gap]),
        build_gwt_sim(
            test.workspace / "gwt",
            mf6,
            gwf_ws=all_ws,
            mvr_ws=gap_ws if file == "mvr" else all_ws,
            sfr_ws=gap_ws if file == "sfr" else all_ws,
        ),
    )


def check_output(idx, test):
    file, gap = test.name.split("-")[-2:]
    kstp, kper = MISSING[gap]
    buff = " ".join(" ".join(test.buffs[2]).split())
    assert f"no flows for time step {kstp} of stress period {kper}" in buff
    assert f"gwf.{file}.bud" in buff


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        xfail=[False, False, True],
    )
    test.run()
