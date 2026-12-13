"""
Test PRT and GWT models that read flows from the budget file of a GWF
model joined to another GWF model by a GWF-GWF exchange.

The budget file has a record of the flows across the exchange, which a
single tracking or transport model does not use. Expect a warning that
names the neighboring flow model and the exchange.

With SAVE_FLOWS in the exchange but not in the GWF models, the file has
only the flows across the exchange. Expect an error that the flows within
the model were not found.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["fmiexg_prt", "fmiexg_gwt", "fmiexg_prt_noja", "fmiexg_gwt_noja"]

nrow, ncol = 2, 3
nper, nstp = 2, 2


def get_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, nstp, 1.0)] * nper)
    return sim


def build_gwf_sim(name, ws, mf6):
    sim = get_sim(name, ws, mf6)
    flopy.mf6.ModflowIms(sim)
    for model, chd in [("left", (0, 10.0)), ("right", (ncol - 1, 1.0))]:
        save_flows = "noja" not in name
        gwf = flopy.mf6.ModflowGwf(sim, modelname=model, save_flows=save_flows)
        flopy.mf6.ModflowGwfdis(gwf, nrow=nrow, ncol=ncol)
        flopy.mf6.ModflowGwfic(gwf, strt=1.0)
        flopy.mf6.ModflowGwfnpf(gwf, save_saturation=True, save_specific_discharge=True)
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=[((0, i, chd[0]), chd[1]) for i in range(nrow)]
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
        exgmnamea="left",
        exgmnameb="right",
        nexg=nrow,
        auxiliary=["ANGLDEGX", "CDIST"],
        exchangedata=[
            ((0, i, ncol - 1), (0, i, 0), 1, 0.5, 0.5, 1.0, 0.0, 1.0)
            for i in range(nrow)
        ],
        save_flows=True,
    )
    return sim


def build_fmi_sim(name, ws, mf6):
    sim = get_sim(name, ws, mf6)
    packagedata = [("GWFHEAD", "../left.hds"), ("GWFBUDGET", "../left.bud")]
    if "prt" in name:
        prt = flopy.mf6.ModflowPrt(sim, modelname="model")
        flopy.mf6.ModflowPrtdis(prt, nrow=nrow, ncol=ncol)
        flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
        flopy.mf6.ModflowPrtprp(
            prt,
            nreleasepts=1,
            packagedata=[(0, (0, 0, 0), 0.5, 1.5, 0.5)],
            perioddata={0: ["FIRST"]},
        )
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="model.trk.csv")
        flopy.mf6.ModflowPrtfmi(prt, packagedata=packagedata)
        ems = flopy.mf6.ModflowEms(sim)
        sim.register_solution_package(ems, [prt.name])
    else:
        gwt = flopy.mf6.ModflowGwt(sim, modelname="model")
        flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
        flopy.mf6.ModflowGwtdis(gwt, nrow=nrow, ncol=ncol)
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)
        flopy.mf6.ModflowGwtadv(gwt)
        flopy.mf6.ModflowGwtssm(gwt)
        flopy.mf6.ModflowGwtfmi(gwt, packagedata=packagedata)
    return sim


def build_models(idx, test):
    mf6 = test.targets["mf6"]
    return (
        build_gwf_sim(test.name, test.workspace, mf6),
        build_fmi_sim(test.name, test.workspace / "fmi", mf6),
    )


def check_output(idx, test):
    # messages may be wrapped over several lines
    output = " ".join(" ".join(test.buffs[1]).split()).upper()
    if "noja" in test.name:
        assert "FLOWJA NOT FOUND" in output
    else:
        assert output.count("FLOW MODEL RIGHT THROUGH EXCHANGE GWF-GWF_1") == 1


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
        xfail=[False, "noja" in name],
    )
    test.run()
