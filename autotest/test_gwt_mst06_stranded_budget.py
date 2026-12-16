"""
Tests the stranded mass budget written to the GWT list file.

Two unconfined cells with linear sorption and first-order decay; a CHD in the
first cell sets the head. Both cells are full in period 1, drain when the CHD
head drops in period 2, and rewet when it rises in period 3.

Checks:
  - the stranded mass budget is not written until a cell is partly saturated,
    so it starts in period 2;
  - it has only the terms the model can produce (no evapotranspiration terms);
  - it closes, and its transfers match the STORAGE-STRANDED term of the model
    budget;
  - after rewetting, everything stranded has returned except what decayed.
"""

import flopy
import numpy as np
from framework import TestFramework

top, bot = 10.0, 0.0
chd_head = [12.0, 5.0, 12.0]
nper, nstp = 3, 2
terms = (
    "STORAGE-AQUEOUS",
    "STORAGE-SORBED",
    "DECAY-AQUEOUS",
    "DECAY-SORBED",
    "MOBILE-DOMAIN",
)


def build_models(test):
    ws = test.workspace
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, nstp, 1.0)] * nper)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple")
    sim.register_ims_package(ims, ["gwf"])
    dis = {"nrow": 1, "ncol": 2, "delr": 10.0, "delc": 10.0, "top": top, "botm": bot}
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=chd_head[0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=0.1, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        auxiliary="CONCENTRATION",
        stress_period_data={
            kper: [[(0, 0, 0), h, 100.0]] for kper, h in enumerate(chd_head)
        },
        pname="CHD",
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imt = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtmst(
        gwt,
        porosity=0.2,
        sorption="linear",
        bulk_density=1700.0,
        distcoef=1e-4,
        first_order_decay=True,
        decay=0.05,
        decay_sorbed=0.02,
    )
    flopy.mf6.ModflowGwtssm(gwt, sources=[["CHD", "AUX", "CONCENTRATION"]])
    flopy.mf6.ModflowGwtoc(gwt, printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim, None


def net_in(cum, term):
    """Net mass that a budget term carries in."""
    col_in = f"{term}_IN" if f"{term}_IN" in cum else term
    return (cum[col_in] - cum[f"{term}_OUT"]).to_numpy()


def check_output(test):
    lst = test.workspace / "gwt.lst"
    strand = flopy.utils.Mf6ListBudget(
        lst, budgetkey="MASS BUDGET FOR STRANDED MASS"
    ).get_dataframes(diff=False, start_datetime=None)[1]
    model = flopy.utils.Mf6ListBudget(
        lst, budgetkey="MASS BUDGET FOR ENTIRE MODEL"
    ).get_dataframes(diff=False, start_datetime=None)[1]

    # -- the model budget is written every time step, the stranded mass budget
    #    only from period 2, when the cells first drain
    assert len(model) == nper * nstp, f"{len(model)} model budgets"
    assert len(strand) == (nper - 1) * nstp, f"{len(strand)} stranded budgets"
    assert np.isclose(strand.index[0], model.index[nstp]), (
        f"stranded mass budget starts at {strand.index[0]}"
    )

    # -- only the terms the model can produce
    found = sorted(c[:-4] for c in strand.columns if c.endswith("_OUT"))
    found = [t for t in found if t != "TOTAL"]
    assert found == sorted(terms), f"stranded mass budget terms {found}"

    # -- the budget closes and matches the model budget
    assert np.allclose(strand["PERCENT_DISCREPANCY"], 0.0, atol=1e-2), (
        f"stranded mass budget does not close {strand['PERCENT_DISCREPANCY']}"
    )
    from_mobile = -net_in(model, "STORAGE-STRANDED")[nstp:]
    to_strand = net_in(strand, "MOBILE-DOMAIN")
    assert np.allclose(to_strand, from_mobile, rtol=1e-6, atol=1e-2), (
        f"stranded {to_strand} and the model budget {from_mobile}"
    )

    # -- mass is stranded and decays while the cells are drained
    held = -net_in(strand, "STORAGE-AQUEOUS") - net_in(strand, "STORAGE-SORBED")
    decayed = -net_in(strand, "DECAY-AQUEOUS") - net_in(strand, "DECAY-SORBED")
    assert held[nstp - 1] > 0.0, f"nothing stranded {held}"
    assert -net_in(strand, "DECAY-AQUEOUS")[nstp - 1] > 0.0, "no dissolved decay"
    assert -net_in(strand, "DECAY-SORBED")[nstp - 1] > 0.0, "no sorbed decay"

    # -- after rewetting, nothing is held and what was stranded has returned
    #    except what decayed; the list file carries about seven significant
    #    digits, so the net transfer is known to a part in a million of the
    #    gross transfer
    assert np.isclose(held[-1], 0.0, atol=1e-2), f"still held {held[-1]}"
    gross = strand["MOBILE-DOMAIN"].to_numpy()[-1]
    assert np.isclose(to_strand[-1], decayed[-1], rtol=0.0, atol=1e-6 * gross), (
        f"net stranded {to_strand[-1]} and decayed {decayed[-1]}"
    )


def test_mf6model(function_tmpdir, targets):
    test = TestFramework(
        name="strandbud",
        workspace=function_tmpdir,
        targets=targets,
        build=build_models,
        check=check_output,
    )
    test.run()
