"""
Test transport in a flow model that loses water through GWF-GWF
exchanges with and without a matching transport exchange.

Model "a" is one cell. It receives water with a concentration or
temperature of 1, from a well or a CHD, and loses it through exchanges
to one-cell models "b" and "c", which have a CHD. Transport is
simulated in "a", and in the mixed cases also in "b", with a transport
exchange between the two. There is no transport model for "c".

Water leaving through either exchange has the cell's concentration or
temperature, so "a" reaches 1 and stays there. SSM reports flow through
the exchanges without a matching transport exchange.

In the inflow cases "c" supplies the water, and "a" loses it through
its CHD. The starting value of 1 in "a" is flushed out by inflow with
a value of zero.

In the pass cases, "a" has no stress packages. It passes water from "c"
to "b", neither with a transport exchange. The nossm cases are the same
without an SSM package, which is an error.

The ifmod cases are the wel cases, with interface models used for the
flow exchanges.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

kinds = ["wel", "chd", "mixed", "inflow", "pass", "nossm", "ifmod"]
cases = [f"{p}_unm_{k}" for p in ("gwt", "gwe") for k in kinds]
exgdata = [[(0, 0, 0), (0, 0, 0), 1, 0.5, 0.5, 1.0]]
dis = {"nrow": 1, "ncol": 1, "top": 1.0, "botm": 0.0}
# heads in b and c
heads = {
    "wel": (0.0, 0.0),
    "chd": (0.0, 0.0),
    "mixed": (0.0, 0.0),
    "inflow": (2.0, 2.0),
    "pass": (0.0, 2.0),
    "nossm": (0.0, 2.0),
    "ifmod": (0.0, 0.0),
}


def build_models(idx, test):
    name = cases[idx]
    p, _, kind = name.split("_")
    P = p.capitalize()
    aux = "CONCENTRATION" if p == "gwt" else "TEMPERATURE"
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, perioddata=[(10.0, 10, 1.0)])
    solver = {
        "inner_dvclose": 1e-10,
        "outer_dvclose": 1e-10,
        "linear_acceleration": "bicgstab",
    }

    # flow
    ims = flopy.mf6.ModflowIms(sim, pname="ims", **solver)
    for m in "abc":
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{m}")
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf, strt=1.0)
        flopy.mf6.ModflowGwfnpf(gwf)
        if m != "a":
            head = heads[kind]["bc".index(m)]
            spd = [[(0, 0, 0), head, 0.0]]
        elif kind in ("pass", "nossm"):
            continue
        elif kind in ("wel", "mixed", "ifmod"):
            flopy.mf6.ModflowGwfwel(
                gwf,
                stress_period_data=[[(0, 0, 0), 2.0, 1.0]],
                auxiliary=[aux],
                pname="stress",
            )
            continue
        else:
            spd = [[(0, 0, 0), 1.0, 1.0]]
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=spd, auxiliary=[aux], pname="stress"
        )
    sim.register_ims_package(ims, ["gwfa", "gwfb", "gwfc"])
    # "a" is the first model in one exchange and the second in the other
    for m1, m2 in ("ab", "ca"):
        flopy.mf6.ModflowGwfgwf(
            sim,
            exgmnamea=f"gwf{m1}",
            exgmnameb=f"gwf{m2}",
            nexg=1,
            exchangedata=exgdata,
            dev_interfacemodel_on=kind == "ifmod",
            filename=f"{m1}{m2}.gwfgwf",
        )

    # transport
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="t.ims", **solver)
    tmodels = "ab" if kind == "mixed" else "a"
    for m in tmodels:
        tsp = getattr(flopy.mf6, f"Modflow{P}")(sim, modelname=f"{p}{m}")

        def package(ftype, **kwargs):
            getattr(flopy.mf6, f"Modflow{P}{ftype}")(tsp, **kwargs)

        package("dis", **dis)
        package("ic", strt=1.0 if kind in ("inflow", "pass") else 0.0)
        package("adv", scheme="upstream")
        if p == "gwt":
            package("mst", porosity=0.1)
        else:
            package(
                "est",
                porosity=0.1,
                heat_capacity_water=1.0 if kind == "mixed" else 2.0,
                density_water=1.0 if kind == "mixed" else 3.0,
                heat_capacity_solid=0.0,
                density_solid=1.0,
            )
        if kind == "pass":
            package("ssm", sources=None)
        elif kind != "nossm":
            package("ssm", sources=[["stress", "AUX", aux]])
        dv = "concentration" if p == "gwt" else "temperature"
        package(
            "oc",
            budgetcsv_filerecord=f"{p}{m}.csv",
            budget_filerecord=f"{p}{m}.cbc",
            saverecord=[(dv, "ALL"), ("BUDGET", "ALL")],
            **{f"{dv}_filerecord": f"{p}{m}.ucn"},
        )
        tsp.name_file.save_flows = True
        flopy.mf6.ModflowGwfgwt(
            sim,
            exgtype=f"GWF6-{p.upper()}6",
            exgmnamea=f"gwf{m}",
            exgmnameb=f"{p}{m}",
            filename=f"{m}.gwf{p}",
        )
    sim.register_ims_package(imst, [f"{p}{m}" for m in tmodels])
    if kind == "mixed":
        getattr(flopy.mf6, f"Modflow{P}{p}")(
            sim,
            exgmnamea=f"{p}a",
            exgmnameb=f"{p}b",
            gwfmodelname1="gwfa",
            gwfmodelname2="gwfb",
            nexg=1,
            exchangedata=exgdata,
            filename=f"ab.{p}{p}",
            **{"dsp_xt3d_off" if p == "gwt" else "cnd_xt3d_off": True},
        )
    return sim


def check_output(idx, test):
    p, _, kind = cases[idx].split("_")
    text = "CONCENTRATION" if p == "gwt" else "TEMPERATURE"
    ucn = flopy.utils.HeadFile(test.workspace / f"{p}a.ucn", text=text)
    cell = ucn.get_alldata().ravel()[-1]
    # the cell holds little water, so its starting value is flushed out
    expected = 0.0 if kind in ("inflow", "pass") else 1.0
    assert np.isclose(cell, expected, atol=1e-6), (cell, expected)

    bud = flopy.utils.CellBudgetFile(test.workspace / f"{p}a.cbc", precision="double")
    ssm = bud.get_data(text="SOURCE-SINK MIX")[-1]
    diag = bud.get_data(text="FLOW-JA-FACE")[-1].ravel()[0]
    csv = flopy.utils.observationfile.CsvFile(test.workspace / f"{p}a.csv").data[-1]

    # water flows out to both b and c, or in mixed only to c without a
    # transport exchange, at a rate of 1 each
    flow = {"mixed": 1.0, "inflow": 0.0, "pass": 1.0}.get(kind, 2.0)
    scale = 1.0 if p == "gwt" or kind == "mixed" else 6.0
    rate = flow * cell * scale
    exgs = [n for n in csv.dtype.names if n.startswith("GWF-GWF(SSM_GWF-GWF_")]
    assert len(exgs) == (2 if kind == "mixed" else 4), csv.dtype.names
    exgin = sum(csv[n] for n in exgs if n.endswith("_IN"))
    exgout = sum(csv[n] for n in exgs if n.endswith("_OUT"))
    assert np.isclose(exgin, 0.0, atol=1e-8), exgin
    assert np.isclose(exgout, rate, atol=1e-8), (exgout, rate)
    # one entry for each exchange, and one for the stress package if any
    nssm = len(exgs) // 2 + (kind != "pass")
    assert len(ssm) == nssm, ssm
    assert np.isclose(diag, 0.0, atol=1e-7), diag
    assert abs(csv["PERCENT_DIFFERENCE"]) < 1e-3 or csv["TOTAL_IN"] < 1e-5


@pytest.mark.parametrize(
    "idx, name",
    [
        pytest.param(
            i, c, marks=[pytest.mark.developmode] if c.endswith("ifmod") else []
        )
        for i, c in enumerate(cases)
    ],
)
def test_mf6model(idx, name, function_tmpdir, targets):
    nossm = name.endswith("nossm")
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=None if nossm else lambda t: check_output(idx, t),
        xfail=nossm,
    )
    test.run()
    if nossm:
        assert any("no matching transport exchange" in l for l in test.buffs[0])
