"""SPC package variables are stored in the SPC package's memory path.

A transport model (GWT or GWE) has two SPC files with different MAXBOUND
values: list input for two WEL packages, or list input for a WEL package
and array input (SPCA) for an array-based RCH package. Through the API,
each SPC package's scalars must be found under "<model>/SPC-<n>", with ID
equal to n and the expected MAXBOUND. The simulation must not warn that a
variable was stored twice.
"""

import os

import flopy
import pytest
from framework import TestFramework
from modflow_devtools.markers import requires_pkg

cases = ["gwt-list", "gwt-array", "gwe-list", "gwe-array"]
NCOL = 3
# MAXBOUND of each SPC file; array input has one value per cell in a layer
MAXBOUNDS = {"list": (1, 2), "array": (1, NCOL)}
TSPNAME = "tsp"


def build_models(idx, test):
    mtype, kind = cases[idx].split("-")
    sim = flopy.mf6.MFSimulation(
        sim_name="spcmempath", exe_name="libmf6", sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])

    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, print_option="NONE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=NCOL, delr=1.0, delc=1.0, top=0.0, botm=-1.0
    )
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 2), 0.0]])
    flopy.mf6.ModflowGwfwel(
        gwf, stress_period_data=[[(0, 0, 0), 1.0]], pname="WEL-1", filename="gwf.wel1"
    )
    if kind == "list":
        flopy.mf6.ModflowGwfwel(
            gwf,
            stress_period_data=[[(0, 0, 1), 1.0]],
            pname="FLOW-2",
            filename="gwf.wel2",
        )
    else:
        flopy.mf6.ModflowGwfrcha(gwf, recharge=0.1, pname="FLOW-2")

    if mtype == "gwt":
        tsp = flopy.mf6.ModflowGwt(sim, modelname=TSPNAME)
        dis, ic, adv, ssm = (
            flopy.mf6.ModflowGwtdis,
            flopy.mf6.ModflowGwtic,
            flopy.mf6.ModflowGwtadv,
            flopy.mf6.ModflowGwtssm,
        )
    else:
        tsp = flopy.mf6.ModflowGwe(sim, modelname=TSPNAME)
        dis, ic, adv, ssm = (
            flopy.mf6.ModflowGwedis,
            flopy.mf6.ModflowGweic,
            flopy.mf6.ModflowGweadv,
            flopy.mf6.ModflowGwessm,
        )
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="NONE",
        linear_acceleration="BICGSTAB",
        filename=f"{TSPNAME}.ims",
    )
    sim.register_ims_package(ims, [TSPNAME])
    dis(tsp, nlay=1, nrow=1, ncol=NCOL, delr=1.0, delc=1.0, top=0.0, botm=-1.0)
    ic(tsp, strt=0.0)
    adv(tsp, scheme="UPSTREAM")
    if mtype == "gwt":
        flopy.mf6.ModflowGwtmst(tsp, porosity=0.3)
    else:
        flopy.mf6.ModflowGweest(
            tsp,
            porosity=0.3,
            heat_capacity_water=4180.0,
            density_water=1000.0,
            heat_capacity_solid=880.0,
            density_solid=2650.0,
        )
    # the variable is named for concentration in flopy for either model type
    flopy.mf6.ModflowUtlspc(
        tsp,
        maxbound=MAXBOUNDS["list"][0],
        perioddata={0: [(0, "concentration", 10.0)]},
        filename=f"{TSPNAME}.spc1",
        pname="SPC-1",
    )
    if kind == "list":
        flopy.mf6.ModflowUtlspc(
            tsp,
            maxbound=MAXBOUNDS["list"][1],
            perioddata={0: [(0, "concentration", 20.0)]},
            filename=f"{TSPNAME}.spc2",
            pname="SPC-2",
        )
    else:
        flopy.mf6.ModflowUtlspca(
            tsp, concentration=20.0, filename=f"{TSPNAME}.spc2", pname="SPC-2"
        )
    ssm(
        tsp,
        sources=[()],
        fileinput=[("WEL-1", f"{TSPNAME}.spc1"), ("FLOW-2", f"{TSPNAME}.spc2")],
    )
    exg = flopy.mf6.ModflowGwfgwt if mtype == "gwt" else flopy.mf6.ModflowGwfgwe
    exg(
        sim,
        exgtype=f"GWF6-{mtype.upper()}6",
        exgmnamea="gwf",
        exgmnameb=TSPNAME,
        filename="flow.exg",
    )
    return sim


def api_func(exe, model_ws, kind):
    from modflowapi import ModflowApi

    tspname = TSPNAME.upper()
    output_file_path = os.path.join(model_ws, "mfsim.stdout")
    mf6 = ModflowApi(exe, working_directory=model_ws)
    mf6.initialize()
    try:
        # SPC package paths among the input variables, by package number
        paths = {}
        for address in mf6.get_input_var_names():
            parts = address.split("/")
            if (
                len(parts) == 3
                and parts[0] == tspname
                and parts[1].startswith("SPC-")
                and parts[2] == "MAXBOUND"
            ):
                paths[int(parts[1][4:])] = f"{parts[0]}/{parts[1]}"
        assert len(paths) == 2, (
            f"SPC MAXBOUND not found in two SPC package paths: {sorted(paths)}"
        )
        maxbounds = []
        for n, path in paths.items():
            pid = mf6.get_value(f"{path}/ID")[0]
            assert pid == n, f"{path}/ID is {pid}"
            maxbounds.append(int(mf6.get_value(f"{path}/MAXBOUND")[0]))
        expected = sorted(MAXBOUNDS[kind])
        assert sorted(maxbounds) == expected, f"MAXBOUND values {maxbounds}"
        mf6.update_until(mf6.get_end_time())
    finally:
        mf6.finalize()

    lst = open(os.path.join(model_ws, "mfsim.lst")).read()
    assert "Already existing variable" not in lst, (
        "a variable was stored twice in the memory manager"
    )
    return True, open(output_file_path).readlines()


@requires_pkg("modflowapi")
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        api_func=lambda exe, ws: api_func(exe, ws, name.split("-")[1]),
    )
    test.run()
