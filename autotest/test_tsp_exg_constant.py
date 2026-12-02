"""
Test a constant concentration (GWT) or temperature (GWE) cell on a
transport exchange.

Two GWF models in a row, a with three columns and a CHD in the first,
b with two columns and a CHD in the second. Water flows from a, across
one exchange, into b's first cell, which is the exchange cell, then to
b's CHD. The water from a's CHD carries a concentration or temperature
of 1. b's exchange cell has a constant concentration or temperature of
0.5 (CNC or CTP).

The constant cell's rate includes what arrives through the exchange,
so model b's budget balances, and the flowja diagonal (the residual)
is zero in every cell.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["exgcnc", "exgctp"]
ncol = {"a": 3, "b": 2}
xorigin = {"a": 0.0, "b": 3.0}
chd = {"a": [[(0, 0, 0), 2.0, 1.0]], "b": [[(0, 0, 1), 0.0, 0.0]]}
cconst = 0.5
exgdata = [((0, 0, 2), (0, 0, 0), 1, 0.5, 0.5, 1.0)]


def build_models(idx, test):
    name = cases[idx]
    gwe = name == "exgctp"
    aux = "TEMPERATURE" if gwe else "CONCENTRATION"
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])

    ims = flopy.mf6.ModflowIms(
        sim, pname="ims", inner_dvclose=1e-10, outer_dvclose=1e-10
    )
    for m in "ab":
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{m}")
        flopy.mf6.ModflowGwfdis(
            gwf, nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m]
        )
        flopy.mf6.ModflowGwfic(gwf)
        flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd[m], auxiliary=[aux])
    sim.register_ims_package(ims, ["gwfa", "gwfb"])
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        nexg=1,
        exgmnamea="gwfa",
        exgmnameb="gwfb",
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
    tnames = []
    for m in "ab":
        if gwe:
            tsp = flopy.mf6.ModflowGwe(sim, modelname=f"gwe{m}", save_flows=True)
            flopy.mf6.ModflowGwedis(
                tsp, nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m]
            )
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
            flopy.mf6.ModflowGwessm(tsp, sources=[["CHD_0", "AUX", aux]])
            if m == "b":
                flopy.mf6.ModflowGwectp(tsp, stress_period_data=[[(0, 0, 0), cconst]])
            flopy.mf6.ModflowGweoc(
                tsp,
                budget_filerecord=f"{tsp.name}.cbc",
                budgetcsv_filerecord=f"{tsp.name}.bud.csv",
                saverecord=[("BUDGET", "ALL")],
            )
            exgtype = "GWF6-GWE6"
        else:
            tsp = flopy.mf6.ModflowGwt(sim, modelname=f"gwt{m}", save_flows=True)
            flopy.mf6.ModflowGwtdis(
                tsp, nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m]
            )
            flopy.mf6.ModflowGwtic(tsp, strt=0.0)
            flopy.mf6.ModflowGwtmst(tsp, porosity=0.1)
            flopy.mf6.ModflowGwtadv(tsp, scheme="upstream")
            flopy.mf6.ModflowGwtssm(tsp, sources=[["CHD_0", "AUX", aux]])
            if m == "b":
                flopy.mf6.ModflowGwtcnc(tsp, stress_period_data=[[(0, 0, 0), cconst]])
            flopy.mf6.ModflowGwtoc(
                tsp,
                budget_filerecord=f"{tsp.name}.cbc",
                budgetcsv_filerecord=f"{tsp.name}.bud.csv",
                saverecord=[("BUDGET", "ALL")],
            )
            exgtype = "GWF6-GWT6"
        tnames.append(tsp.name)
        flopy.mf6.ModflowGwfgwt(
            sim,
            exgtype=exgtype,
            exgmnamea=f"gwf{m}",
            exgmnameb=tsp.name,
            filename=f"{m}.{exgtype.lower()}",
        )
    sim.register_ims_package(imst, tnames)
    if gwe:
        flopy.mf6.ModflowGwegwe(
            sim,
            exgtype="GWE6-GWE6",
            nexg=1,
            exgmnamea="gwea",
            exgmnameb="gweb",
            gwfmodelname1="gwfa",
            gwfmodelname2="gwfb",
            cnd_xt3d_off=True,
            exchangedata=exgdata,
            filename=f"{name}.gwegwe",
        )
    else:
        flopy.mf6.ModflowGwtgwt(
            sim,
            exgtype="GWT6-GWT6",
            nexg=1,
            exgmnamea="gwta",
            exgmnameb="gwtb",
            gwfmodelname1="gwfa",
            gwfmodelname2="gwfb",
            dsp_xt3d_off=True,
            exchangedata=exgdata,
            filename=f"{name}.gwtgwt",
        )
    return sim


def check_output(idx, test):
    sim = test.sims[0]
    pfx = "gwe" if cases[idx] == "exgctp" else "gwt"
    ctext = "CTP" if pfx == "gwe" else "CNC"

    for m in "ab":
        mdl = sim.get_model(f"{pfx}{m}")
        grb = flopy.mf6.utils.MfGrdFile(test.workspace / f"gwf{m}.dis.grb")
        ia = grb.ia
        cbc = mdl.output.budget()
        fja = cbc.get_data(text="FLOW-JA-FACE")[-1].flatten()
        res = fja[ia[:-1]]
        assert np.allclose(res, 0.0, atol=1e-8), f"{mdl.name} residual {res}"

        bud = mdl.output.budgetcsv().data[-1]
        assert abs(bud["PERCENT_DIFFERENCE"]) < 1e-6, mdl.name

        if m == "b":
            # inflow through the exchange less outflow to the neighbor
            exg = [k for k in bud.dtype.names if k.startswith("FLOW-JA-FACE(")]
            exgin = sum(bud[k] if k.endswith("_IN") else -bud[k] for k in exg)
            qnbr = -fja[ia[0] + 1]
            q = cbc.get_data(text=ctext)[-1]["q"][0]
            assert np.isclose(q, -(exgin - qnbr)), (q, exgin, qnbr)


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
