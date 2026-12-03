"""
Particles at the water table, within roundoff of a convertible cell's
saturated top.

The saturated top is computed from the cell's elevations and saturation,
so a particle released at the water table, e.g. at the simulated head,
may be an ulp or a few above it. Such a particle isn't dry: it's tracked
like one exactly at the top, whatever the dry tracking method.

A single unconfined row with no vertical flow. One particle per cell is
released a few ulps above the saturated top, and one well above it, which
the dry tracking method still applies to: DROP drops it to the water table,
STOP terminates it, STAY keeps it in its release cell.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtwt"
METHODS = ["drop", "stop", "stay"]
cases = [f"{simname}_{m}" for m in METHODS]

ncol = 10
top, bot = 10.0, 3.0
hleft, hright = 8.3, 4.1
perlen = 1.0e4
porosity = 0.1
# how far above the saturated top the near particles are, all within
# is_close. At least 2, so the premise holds if the saturated top is
# computed with a fused multiply-add.
ULPS = (2, 4, 8, 16, 32)
FAR = 1.0e-6

DROPPED, TERMINATE = 6, 3
TERM_INACTIVE = 7


def float_exactly(sim):
    sim.simulation_data.float_precision = 17
    sim.simulation_data.float_characters = 26


def add_dis(model):
    gwf = isinstance(model, flopy.mf6.ModflowGwf)
    cls = flopy.mf6.ModflowGwfdis if gwf else flopy.mf6.ModflowPrtdis
    cls(model, nlay=1, nrow=1, ncol=ncol, delr=1.0, delc=1.0, top=top, botm=bot)


def tdis(sim):
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    float_exactly(sim)
    tdis(sim)
    gwfname = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname, save_flows=True)
    add_dis(gwf)
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=1, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hleft)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), hleft], [(0, 0, ncol - 1), hright]]
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim)
    return sim


def saturated_tops(name, ws):
    gwfname = get_model_name(name, "gwf")
    bud = flopy.utils.CellBudgetFile(Path(ws) / f"{gwfname}.bud")
    sat = bud.get_data(text="DATA-SAT")[0]["sat"]
    return bot + sat * (top - bot)


def build_prt_sim(name, gwf_ws, prt_ws, mf6, method, zs):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    float_exactly(sim)
    tdis(sim)
    prtname = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prtname)
    add_dis(prt)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=len(zs),
        packagedata=[[i, (0, 0, j), j + 0.5, 0.5, z] for i, (j, z) in enumerate(zs)],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dry_tracking_method=method,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=[f"{prtname}.trk.csv"])
    gwfname = get_model_name(name, "gwf")
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", Path(gwf_ws) / f"{gwfname}.hds"),
            ("GWFBUDGET", Path(gwf_ws) / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{prtname}.ems")
    sim.register_solution_package(ems, [prt.name])
    return sim


def build_models(test, method):
    mf6 = test.targets["mf6"]
    # the release points depend on the flow solution, so run it first
    gwf_sim = build_gwf_sim(test.name, test.workspace, mf6)
    gwf_sim.write_simulation(silent=True)
    assert gwf_sim.run_simulation(silent=True)[0]
    ts = saturated_tops(test.name, test.workspace)
    # near particles in cells 1-5, the far one in cell 6
    zs = [(j, float(ts[j] + k * np.spacing(ts[j]))) for j, k in zip(range(1, 6), ULPS)]
    zs.append((6, float(ts[6] + FAR)))
    test.zs = zs
    prt_sim = build_prt_sim(
        test.name, test.workspace, test.workspace / "prt", mf6, method, zs
    )
    return gwf_sim, prt_sim


def check_output(test, method):
    prtname = get_model_name(test.name, "prt")
    trk = pd.read_csv(test.workspace / "prt" / f"{prtname}.trk.csv")
    near = trk[trk.irpt <= len(ULPS)]
    far = trk[trk.irpt == len(ULPS) + 1]

    # near particles aren't dry: none is dropped, terminated as inactive,
    # or kept in its release cell
    assert not (near.ireason == DROPPED).any(), near[near.ireason == DROPPED]
    last = near.groupby("irpt").tail(1)
    assert (last.istatus != TERM_INACTIVE).all(), last
    assert (last.icell == ncol).all(), f"not tracked to the end of the row:\n{last}"

    # the far particle is dry
    if method == "drop":
        assert (far.ireason == DROPPED).sum() == 1, far
    elif method == "stop":
        end = far[far.ireason == TERMINATE]
        assert len(end) == 1 and end.istatus.iloc[0] == TERM_INACTIVE, far
        assert end.t.iloc[0] == 0.0, far
    else:
        assert (far.icell == far.icell.iloc[0]).all(), far


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    method = name.split("_")[-1]
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(t, method),
        check=lambda t: check_output(t, method),
        targets=targets,
        compare=None,
    )
    test.run()
