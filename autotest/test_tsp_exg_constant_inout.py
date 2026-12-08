"""
Test CNC and CTP budget totals at a constant concentration (GWT) or
temperature (GWE) cell with exchange connections carrying flow in
opposite directions.

One row of three cells: a well injecting water with a concentration or
temperature of 1 in the first, a constant concentration or temperature
of 0.5 in the second, a CHD in the third. Water flows through the
constant cell from the first cell to the third.

Model "whole" has all three cells. In the split version, model "mid"
has the constant cell only, and model "end" has the other two, with the
middle cell inactive. The constant cell's connections to the end cells
are exchange connections.

The CNC or CTP IN and OUT totals in the list budget are the same in the
split and whole versions: IN is what leaves for the third cell and OUT
is what arrives from the first.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["inoutcnc", "inoutctp"]
q = 1.0
cconst = 0.5
wel = [[(0, 0, 0), q, 1.0]]
chd = [[(0, 0, 2), 0.0]]
# name: idomain, wel, chd, constant cell
models = {
    "whole": ([1, 1, 1], wel, chd, (0, 0, 1)),
    "mid": ([1], None, None, (0, 0, 0)),
    "end": ([1, 0, 1], wel, chd, None),
}
exgdata = [
    [(0, 0, 0), (0, 0, 0), 1, 0.5, 0.5, 1.0],
    [(0, 0, 0), (0, 0, 2), 1, 0.5, 0.5, 1.0],
]


def add_flow_model(sim, name, aux):
    idomain, wel, chd, _ = models[name]
    gwf = flopy.mf6.ModflowGwf(sim, modelname=f"f{name}")
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=len(idomain), top=1.0, botm=0.0, idomain=idomain
    )
    flopy.mf6.ModflowGwfic(gwf)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    if wel:
        flopy.mf6.ModflowGwfwel(
            gwf, stress_period_data=wel, auxiliary=[aux], pname="wel"
        )
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    return gwf


def add_transport_model(sim, name, gwe, aux):
    idomain, wel, _, const = models[name]
    spd = [[const, cconst]] if const else None
    dis = {
        "nrow": 1,
        "ncol": len(idomain),
        "top": 1.0,
        "botm": 0.0,
        "idomain": idomain,
    }
    if gwe:
        tsp = flopy.mf6.ModflowGwe(sim, modelname=f"t{name}")
        flopy.mf6.ModflowGwedis(tsp, **dis)
        flopy.mf6.ModflowGweic(tsp, strt=0.0)
        flopy.mf6.ModflowGweest(
            tsp,
            porosity=0.1,
            heat_capacity_water=1.0,
            density_water=1.0,
            heat_capacity_solid=1.0,
            density_solid=1.0,
        )
        flopy.mf6.ModflowGweadv(tsp, scheme="upstream")
        if wel:
            flopy.mf6.ModflowGwessm(tsp, sources=[["wel", "AUX", aux]])
        if spd:
            flopy.mf6.ModflowGwectp(tsp, stress_period_data=spd, pname="const")
        oc = flopy.mf6.ModflowGweoc
        exgtype = "GWF6-GWE6"
    else:
        tsp = flopy.mf6.ModflowGwt(sim, modelname=f"t{name}")
        flopy.mf6.ModflowGwtdis(tsp, **dis)
        flopy.mf6.ModflowGwtic(tsp, strt=0.0)
        flopy.mf6.ModflowGwtmst(tsp, porosity=0.1)
        flopy.mf6.ModflowGwtadv(tsp, scheme="upstream")
        if wel:
            flopy.mf6.ModflowGwtssm(tsp, sources=[["wel", "AUX", aux]])
        if spd:
            flopy.mf6.ModflowGwtcnc(tsp, stress_period_data=spd, pname="const")
        oc = flopy.mf6.ModflowGwtoc
        exgtype = "GWF6-GWT6"
    oc(tsp, budgetcsv_filerecord=f"{tsp.name}.bud.csv")
    flopy.mf6.ModflowGwfgwt(
        sim,
        exgtype=exgtype,
        exgmnamea=f"f{name}",
        exgmnameb=tsp.name,
        filename=f"{name}.{exgtype.lower()}",
    )
    return tsp


def build_models(idx, test):
    name = cases[idx]
    gwe = name == "inoutctp"
    aux = "TEMPERATURE" if gwe else "CONCENTRATION"
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 10, 1.0)])

    ims = flopy.mf6.ModflowIms(
        sim, pname="ims", inner_dvclose=1e-10, outer_dvclose=1e-10
    )
    for m in models:
        add_flow_model(sim, m, aux)
    sim.register_ims_package(ims, [f"f{m}" for m in models])
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgmnamea="fmid",
        exgmnameb="fend",
        nexg=len(exgdata),
        exchangedata=exgdata,
        filename=f"{name}.gwfgwf",
    )

    imst = flopy.mf6.ModflowIms(
        sim,
        pname="imst",
        linear_acceleration="bicgstab",
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        filename=f"{name}.tsp.ims",
    )
    for m in models:
        add_transport_model(sim, m, gwe, aux)
    sim.register_ims_package(imst, [f"t{m}" for m in models])
    exg = {
        "exgmnamea": "tmid",
        "exgmnameb": "tend",
        "gwfmodelname1": "fmid",
        "gwfmodelname2": "fend",
        "nexg": len(exgdata),
        "exchangedata": exgdata,
        "filename": f"{name}.tsptsp",
    }
    if gwe:
        flopy.mf6.ModflowGwegwe(sim, cnd_xt3d_off=True, **exg)
    else:
        flopy.mf6.ModflowGwtgwt(sim, dsp_xt3d_off=True, **exg)
    return sim


def check_output(idx, test):
    sim = test.sims[0]
    ctext = "CTP" if cases[idx] == "inoutctp" else "CNC"
    for name in ("whole", "mid"):
        bud = sim.get_model(f"t{name}").output.budgetcsv().data
        ratein = bud[f"{ctext}(CONST)_IN"][-1]
        rateout = bud[f"{ctext}(CONST)_OUT"][-1]
        assert np.isclose(ratein, q * cconst), (name, ratein)
        assert np.isclose(rateout, q * 1.0), (name, rateout)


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
