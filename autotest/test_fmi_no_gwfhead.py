"""
A transport or particle tracking model reading flows from files without
a GWF head file cannot tell when a cell is dry, so the FMI Package warns
when GWFHEAD is missing. The flow model has a dry top layer.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["fmi-gwt-hds", "fmi-gwt-nohds", "fmi-prt-hds", "fmi-prt-nohds"]
nlay, nrow, ncol = 2, 1, 5
top, botm = 10.0, [5.0, 0.0]
warning = "GWFHEAD not specified"


def build_gwf_sim(ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=botm)
    flopy.mf6.ModflowGwfic(gwf, strt=3.0)
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=1, save_saturation=True, save_specific_discharge=True
    )
    flopy.mf6.ModflowGwfchd(
        gwf,
        pname="CHD-1",
        auxiliary=["CONCENTRATION"],
        stress_period_data=[((1, 0, 0), 3.0, 1.0), ((1, 0, ncol - 1), 2.0, 0.0)],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def fmi_packagedata(name, gwf_ws):
    pd = [("GWFBUDGET", gwf_ws / "gwf.bud", None)]
    if "nohds" not in name:
        pd.append(("GWFHEAD", gwf_ws / "gwf.hds", None))
    return pd


def build_gwt_sim(name, ws, gwf_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name="gwt", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    sim.register_ims_package(ims, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=botm)
    flopy.mf6.ModflowGwtic(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.2)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtfmi(gwt, packagedata=fmi_packagedata(name, gwf_ws))
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    return sim


def build_prt_sim(name, ws, gwf_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name="prt", sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=botm)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.2)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (1, 0, 1), 1.5, 0.5, 2.5)],
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtfmi(prt, packagedata=fmi_packagedata(name, gwf_ws))
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, [prt.name])
    return sim


def build_models(idx, test):
    name = cases[idx]
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    build = build_gwt_sim if "gwt" in name else build_prt_sim
    return (
        build_gwf_sim(gwf_ws, mf6),
        build(name, test.workspace / name.split("-")[1], gwf_ws, mf6),
    )


def check_output(idx, test):
    warned = any(warning in line for line in test.buffs[1])
    assert warned == ("nohds" in cases[idx])


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
    )
    test.run()
