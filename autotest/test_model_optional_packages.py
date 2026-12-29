"""
Two models of the same type in one simulation, where only the first has an
optional package or option. The second model should run without it.
"""

import flopy
import pytest
from framework import TestFramework

cases = [
    "optpkg-gwf",
    "optpkg-gwt",
    "optpkg-gwe",
    "optpkg-chf",
    "optpkg-olf",
    "optpkg-prt",
    "optpkg-csub",
]
ncol = 3
names = ["a", "b"]
lag_warning = "EFFECTIVE_STRESS_LAG HAS BEEN SPECIFIED BUT HAS NO EFFECT"


def add_gwf(sim, name, oc):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=ncol)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 1.0]])
    if oc:
        flopy.mf6.ModflowGwfoc(
            gwf, head_filerecord=f"{name}.out", saverecord=[("HEAD", "LAST")]
        )
    return gwf


def add_gwt(sim, name, oc):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=name)
    flopy.mf6.ModflowGwtdis(gwt, nrow=1, ncol=ncol)
    flopy.mf6.ModflowGwtic(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(0, 0, 0), 1.0]])
    if oc:
        flopy.mf6.ModflowGwtoc(
            gwt,
            concentration_filerecord=f"{name}.out",
            saverecord=[("CONCENTRATION", "LAST")],
        )


def add_gwe(sim, name, oc):
    gwe = flopy.mf6.ModflowGwe(sim, modelname=name)
    flopy.mf6.ModflowGwedis(gwe, nrow=1, ncol=ncol)
    flopy.mf6.ModflowGweic(gwe)
    flopy.mf6.ModflowGweest(
        gwe, porosity=0.1, heat_capacity_solid=1.0, density_solid=1.0
    )
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[[(0, 0, 0), 1.0]])
    if oc:
        flopy.mf6.ModflowGweoc(
            gwe,
            temperature_filerecord=f"{name}.out",
            saverecord=[("TEMPERATURE", "LAST")],
        )


def add_chf(sim, name, oc):
    chf = flopy.mf6.ModflowChf(sim, modelname=name)
    flopy.mf6.ModflowChfdisv1D(
        chf,
        nodes=ncol,
        nvert=ncol + 1,
        width=1.0,
        bottom=0.0,
        vertices=[[i, float(i), 0.0] for i in range(ncol + 1)],
        cell1d=[[i, 0.5, 2, i, i + 1] for i in range(ncol)],
    )
    flopy.mf6.ModflowChfic(chf, strt=1.0)
    flopy.mf6.ModflowChfdfw(chf, manningsn=0.03)
    flopy.mf6.ModflowChfchd(chf, stress_period_data=[[(0,), 1.0]])
    if oc:
        flopy.mf6.ModflowChfoc(
            chf, stage_filerecord=f"{name}.out", saverecord=[("STAGE", "LAST")]
        )


def add_olf(sim, name, oc):
    olf = flopy.mf6.ModflowOlf(sim, modelname=name)
    flopy.mf6.ModflowOlfdis2D(olf, nrow=1, ncol=ncol, delr=1.0, delc=1.0, bottom=0.0)
    flopy.mf6.ModflowOlfic(olf, strt=1.0)
    flopy.mf6.ModflowOlfdfw(olf, manningsn=0.03)
    flopy.mf6.ModflowOlfchd(olf, stress_period_data=[[(0, 0), 1.0]])
    if oc:
        flopy.mf6.ModflowOlfoc(
            olf, stage_filerecord=f"{name}.out", saverecord=[("STAGE", "LAST")]
        )


def add_prt(sim, name, oc):
    prt = flopy.mf6.ModflowPrt(sim, modelname=name)
    flopy.mf6.ModflowPrtdis(prt, nrow=1, ncol=ncol)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (0, 0, 1), 1.5, 0.5, 0.5)],
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-5,
    )
    if oc:
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=f"{name}.out")


def add_csub(sim, name, first):
    gwf = add_gwf(sim, name, True)
    flopy.mf6.ModflowGwfsto(gwf, ss=0.0, transient={0: True})
    flopy.mf6.ModflowGwfcsub(
        gwf,
        head_based=True,
        effective_stress_lag=first or None,
        ninterbeds=0,
        cg_ske_cr=1e-3,
    )


add_model = {
    "gwf": add_gwf,
    "gwt": add_gwt,
    "gwe": add_gwe,
    "chf": add_chf,
    "olf": add_olf,
    "prt": add_prt,
    "csub": add_csub,
}


def build_models(idx, test):
    kind = cases[idx].split("-")[1]
    sim = flopy.mf6.MFSimulation(sim_name=cases[idx], sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim)
    if kind == "prt":
        flow_names = [f"gwf{name}" for name in names]
        for name in flow_names:
            add_gwf(sim, name, False)
    for name in names:
        add_model[kind](sim, name, name == "a")
    ims = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    if kind == "prt":
        sim.register_solution_package(ims, flow_names)
        ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
        sim.register_solution_package(ems, names)
        for flow_name, name in zip(flow_names, names):
            flopy.mf6.ModflowGwfprt(
                sim,
                exgtype="GWF6-PRT6",
                exgmnamea=flow_name,
                exgmnameb=name,
                filename=f"{name}.gwfprt",
            )
    return sim


def check_output(idx, test):
    ws = test.workspace
    assert (ws / "a.out").stat().st_size > 0
    if cases[idx] == "optpkg-csub":
        assert lag_warning in (ws / "a.lst").read_text()
        assert lag_warning not in (ws / "b.lst").read_text()
    else:
        assert not (ws / "b.out").exists()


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
