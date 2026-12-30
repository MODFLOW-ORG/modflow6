"""
A transport model reading flows from files stops with an error if the GWF
budget or head file has no records for a stress period before the last one
in the file. The flow model has one time step in each of three periods.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["fmi-gap-bud", "fmi-gap-hds"]
errors = ["TIME DISCRETIZATION IN BUDGET FILE", "PERIOD NUMBER IN HEAD FILE"]
saved_in_gap = [("HEAD", "ALL"), ("BUDGET", "ALL")]
nlay, nrow, ncol = 1, 1, 5
top, botm = 1.0, 0.0
nper = 3
perioddata = [(1.0, 1, 1.0)] * nper


def build_gwf_sim(idx, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, save_saturation=True, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            i: [((0, 0, 0), 2.0 + i), ((0, 0, ncol - 1), 1.0)] for i in range(nper)
        },
    )
    save_all = [("HEAD", "ALL"), ("BUDGET", "ALL")]
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord={0: save_all, 1: [saved_in_gap[idx]], 2: save_all},
    )
    return sim


def build_gwt_sim(ws, gwf_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name="gwt", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=botm)
    flopy.mf6.ModflowGwtic(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.2)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtfmi(
        gwt,
        packagedata=[
            ("GWFBUDGET", gwf_ws / "gwf.bud", None),
            ("GWFHEAD", gwf_ws / "gwf.hds", None),
        ],
    )
    return sim


def build_models(idx, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    return (
        build_gwf_sim(idx, gwf_ws, mf6),
        build_gwt_sim(test.workspace / "gwt", gwf_ws, mf6),
    )


def check_output(idx, test):
    assert any(errors[idx] in line for line in test.buffs[1])
    # the message names output control as a possible cause
    assert "OUTPUT CONTROL" in " ".join(" ".join(test.buffs[1]).split())


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        xfail=[False, True],
    )
    test.run()
