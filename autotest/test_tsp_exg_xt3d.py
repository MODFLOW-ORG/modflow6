"""
Test FLOW-JA-FACE next to a transport exchange with XT3D dispersion
(GWT) or conduction (GWE).

Two models of 6 rows and 5 columns, side by side, with an exchange
connection in each row. Constant heads around the outside of the pair
make water flow at an angle to the grid, so XT3D has cross terms.

The interface model calculates the flows through faces next to the
exchange. FLOW-JA-FACE includes those flows, so the flowja diagonal (the
residual) is zero in every cell.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["xt3ddsp", "xt3dcnd"]
nrow, ncol = 6, 5
xorigin = {"a": 0.0, "b": float(ncol)}
exgdata = [
    [(0, i, ncol - 1), (0, i, 0), 1, 0.5, 0.5, 1.0, 0.0, 1.0] for i in range(nrow)
]


def get_chd(m):
    """Constant heads, with a concentration or temperature of 1 in the
    first three rows of the first column of a, and 0 elsewhere."""
    j0 = int(xorigin[m])
    spd = []
    for i in range(nrow):
        for j in range(ncol):
            jj = j + j0
            if i in (0, nrow - 1) or jj in (0, 2 * ncol - 1):
                head = 2.0 - 0.1 * (jj + 0.5) - 0.2 * (i + 0.5)
                spd.append([(0, i, j), head, float(i < 3 and jj == 0)])
    return spd


def build_models(idx, test):
    name = cases[idx]
    gwe = name == "xt3dcnd"
    aux = "TEMPERATURE" if gwe else "CONCENTRATION"
    exgtype = "GWF6-GWE6" if gwe else "GWF6-GWT6"
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(2.0, 10, 1.0)])
    solver = {
        "linear_acceleration": "bicgstab",
        "inner_dvclose": 1e-10,
        "outer_dvclose": 1e-10,
        "rcloserecord": 1e-10,
        "outer_maximum": 100,
    }
    exg = {
        "nexg": nrow,
        "auxiliary": ["ANGLDEGX", "CDIST"],
        "exchangedata": exgdata,
    }

    ims = flopy.mf6.ModflowIms(sim, pname="ims", **solver)
    for m in "ab":
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{m}")
        flopy.mf6.ModflowGwfdis(
            gwf, nrow=nrow, ncol=ncol, top=1.0, botm=0.0, xorigin=xorigin[m]
        )
        flopy.mf6.ModflowGwfic(gwf, strt=1.0)
        flopy.mf6.ModflowGwfnpf(gwf, k=1.0, save_specific_discharge=True)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=get_chd(m), auxiliary=[aux])
    sim.register_ims_package(ims, ["gwfa", "gwfb"])
    flopy.mf6.ModflowGwfgwf(
        sim, exgmnamea="gwfa", exgmnameb="gwfb", filename=f"{name}.gwfgwf", **exg
    )

    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename=f"{name}.tsp.ims", **solver)
    for m in "ab":
        dis = {
            "nrow": nrow,
            "ncol": ncol,
            "top": 1.0,
            "botm": 0.0,
            "xorigin": xorigin[m],
        }
        if gwe:
            tsp = flopy.mf6.ModflowGwe(sim, modelname=f"tsp{m}", save_flows=True)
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
            flopy.mf6.ModflowGwecnd(tsp, alh=1.0, ath1=0.01, ktw=0.0, kts=0.0)
            flopy.mf6.ModflowGwessm(tsp, sources=[["CHD_0", "AUX", aux]])
            oc = flopy.mf6.ModflowGweoc
        else:
            tsp = flopy.mf6.ModflowGwt(sim, modelname=f"tsp{m}", save_flows=True)
            flopy.mf6.ModflowGwtdis(tsp, **dis)
            flopy.mf6.ModflowGwtic(tsp, strt=0.0)
            flopy.mf6.ModflowGwtmst(tsp, porosity=0.1)
            flopy.mf6.ModflowGwtadv(tsp, scheme="upstream")
            flopy.mf6.ModflowGwtdsp(tsp, alh=1.0, ath1=0.01)
            flopy.mf6.ModflowGwtssm(tsp, sources=[["CHD_0", "AUX", aux]])
            oc = flopy.mf6.ModflowGwtoc
        oc(tsp, budget_filerecord=f"{tsp.name}.cbc", saverecord=[("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwt(
            sim,
            exgtype=exgtype,
            exgmnamea=f"gwf{m}",
            exgmnameb=tsp.name,
            filename=f"{m}.{exgtype.lower()}",
        )
    sim.register_ims_package(imst, ["tspa", "tspb"])
    exgcls = flopy.mf6.ModflowGwegwe if gwe else flopy.mf6.ModflowGwtgwt
    exgcls(
        sim,
        exgmnamea="tspa",
        exgmnameb="tspb",
        gwfmodelname1="gwfa",
        gwfmodelname2="gwfb",
        filename=f"{name}.tsptsp",
        **exg,
    )
    return sim


def check_output(idx, test):
    sim = test.sims[0]
    for m in "ab":
        mdl = sim.get_model(f"tsp{m}")
        ia = flopy.mf6.utils.MfGrdFile(test.workspace / f"gwf{m}.dis.grb").ia
        fja = mdl.output.budget().get_data(text="FLOW-JA-FACE")[-1].flatten()
        res = fja[ia[:-1]]
        assert np.allclose(res, 0.0, atol=1e-7), f"{mdl.name} residual {res}"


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
