"""
Test that GWT-GWT and GWE-GWE exchanges require flows from GWF models in
the same simulation. Two joined GWF models are run first, then two joined
transport models that read flows from the GWF files. Expect an error that
names each of the transport models.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["exgflow_gwt", "exgflow_gwe"]

nrow, ncol = 2, 3
models = ["left", "right"]
exchangedata = [
    ((0, i, ncol - 1), (0, i, 0), 1, 0.5, 0.5, 1.0, 0.0, 1.0) for i in range(nrow)
]


def get_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    return sim


def build_gwf_sim(name, ws, mf6):
    sim = get_sim(name, ws, mf6)
    for model, (col, head) in zip(models, [(0, 10.0), (ncol - 1, 1.0)]):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=model, save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, nrow=nrow, ncol=ncol)
        flopy.mf6.ModflowGwfic(gwf, strt=1.0)
        flopy.mf6.ModflowGwfnpf(gwf, save_saturation=True, save_specific_discharge=True)
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=[((0, i, col), head) for i in range(nrow)]
        )
        flopy.mf6.ModflowGwfoc(
            gwf,
            budget_filerecord=f"{model}.bud",
            head_filerecord=f"{model}.hds",
            saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        )
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        exgmnamea=models[0],
        exgmnameb=models[1],
        nexg=nrow,
        auxiliary=["ANGLDEGX", "CDIST"],
        exchangedata=exchangedata,
        save_flows=True,
    )
    return sim


def build_tsp_sim(name, ws, mf6):
    sim = get_sim(name, ws, mf6)
    for model in models:
        packagedata = [
            ("GWFHEAD", f"../{model}.hds"),
            ("GWFBUDGET", f"../{model}.bud"),
        ]
        if "gwt" in name:
            gwt = flopy.mf6.ModflowGwt(sim, modelname=f"t{model}")
            flopy.mf6.ModflowGwtdis(gwt, nrow=nrow, ncol=ncol)
            flopy.mf6.ModflowGwtic(gwt, strt=0.0)
            flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)
            flopy.mf6.ModflowGwtadv(gwt)
            flopy.mf6.ModflowGwtssm(gwt)
            flopy.mf6.ModflowGwtfmi(gwt, packagedata=packagedata)
        else:
            gwe = flopy.mf6.ModflowGwe(sim, modelname=f"t{model}")
            flopy.mf6.ModflowGwedis(gwe, nrow=nrow, ncol=ncol)
            flopy.mf6.ModflowGweic(gwe, strt=0.0)
            flopy.mf6.ModflowGweest(
                gwe, porosity=0.1, heat_capacity_solid=800.0, density_solid=2500.0
            )
            flopy.mf6.ModflowGweadv(gwe)
            flopy.mf6.ModflowGwessm(gwe)
            flopy.mf6.ModflowGwefmi(gwe, packagedata=packagedata)
    exg, exgtype = (
        (flopy.mf6.ModflowGwtgwt, "GWT6-GWT6")
        if "gwt" in name
        else (flopy.mf6.ModflowGwegwe, "GWE6-GWE6")
    )
    exg(
        sim,
        exgtype=exgtype,
        exgmnamea=f"t{models[0]}",
        exgmnameb=f"t{models[1]}",
        gwfmodelname1=models[0],
        gwfmodelname2=models[1],
        nexg=nrow,
        auxiliary=["ANGLDEGX", "CDIST"],
        exchangedata=exchangedata,
    )
    return sim


def build_models(idx, test):
    mf6 = test.targets["mf6"]
    return (
        build_gwf_sim(test.name, test.workspace, mf6),
        build_tsp_sim(test.name, test.workspace / "tsp", mf6),
    )


def check_output(idx, test):
    # messages may be wrapped over several lines
    output = " ".join(" ".join(test.buffs[1]).split()).upper()
    mtype = "GWT" if "gwt" in test.name else "GWE"
    for model in models:
        assert (
            f"REQUIRES THAT {mtype} MODEL T{model.upper()} GET ITS FLOWS FROM A "
            "GWF MODEL IN THE SAME SIMULATION"
        ) in output


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
        xfail=[False, True],
    )
    test.run()
