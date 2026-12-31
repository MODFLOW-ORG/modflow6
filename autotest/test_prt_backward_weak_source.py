"""
Test weak sources in backward tracking and weak sinks in forward tracking.

A one-row confined strip with flow from left to right between constant
heads, an injection well, and farther right an extraction well. Neither
well captures or supplies all the flow through its cell. The weak-sink
option applies only to the injection well when tracking backward, and
only to the extraction well when tracking forward.

In each direction one particle starts upgradient of both wells and one
downgradient of both. The particle that meets the wells stops at the weak
source (status 4) or weak sink (status 3) with STOP_AT_WEAK_SINK, else
passes through it and reports a weak sink event. The other ends in the
constant-head cell, which has no exit face (status 5), with or without
the option.
"""

import flopy
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_ireason_code, get_model_name

simname = "bkw"

ncol, delr, top = 12, 10.0, 10.0
perlen = 2000.0
injection, extraction = 4, 8  # 1-based columns
left, right = 2, 11  # release columns

WEAK_SINK, WEAK_SOURCE, NO_EXITS = 3, 4, 5

# name: (backward, stop_at_weak_sink, stop_at_weak_source, track_weaksource, error)
cases = {
    "bwd_stop": (True, True, False, False, None),
    "bwd_src": (True, False, True, False, None),
    "bwd_pass": (True, False, False, False, None),
    "bwd_tsrc": (True, False, False, True, None),
    "fwd_stop": (False, True, False, False, None),
    "fwd_pass": (False, False, False, False, None),
    "fwd_src": (
        False,
        False,
        True,
        False,
        "STOP_AT_WEAK_SOURCE can only be specified in a backward tracking simulation",
    ),
    "fwd_tsrc": (
        False,
        False,
        False,
        True,
        "TRACK_WEAKSOURCE can only be specified in a backward tracking simulation",
    ),
}


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=top, botm=0.0
    )
    flopy.mf6.ModflowGwfic(gwf, strt=2 * top)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [(0, 0, 0), 2 * top + 2.0],
            [(0, 0, ncol - 1), 2 * top],
        ],
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data=[
            [(0, 0, injection - 1), 0.05],
            [(0, 0, extraction - 1), -0.05],
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(
    name, gwf_ws, prt_ws, mf6, backward, stop_sink, stop_src, track_weaksource
):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(sim, backward=backward, perioddata=[(perlen, 1, 1.0)])
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=top, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=2,
        packagedata=[
            [i, (0, 0, col - 1), (col - 0.5) * delr, 0.5, 5.0]
            for i, col in enumerate([left, right])
        ],
        nreleasetimes=1,
        releasetimes=[(perlen if backward else 0.0,)],
        exit_solve_tolerance=1e-5,
        stop_at_weak_sink=stop_sink,
        stop_at_weak_source=stop_src,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        trackcsv_filerecord=[f"{prt_name}.trk.csv"],
        track_weaksource=track_weaksource,
    )
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    backward, stop_sink, stop_src, track_weaksource, _ = cases[case]
    return (
        build_gwf_sim(test.name, gwf_ws, mf6),
        build_prt_sim(
            test.name,
            gwf_ws,
            prt_ws,
            mf6,
            backward,
            stop_sink,
            stop_src,
            track_weaksource,
        ),
    )


def check_output(case, test):
    backward, stop_sink, stop_src, track_weaksource, error = cases[case]
    if error:
        lst = " ".join((test.workspace / "prt" / "mfsim.lst").read_text().split())
        assert error in lst
        return

    stop = stop_sink or stop_src
    trk = test.workspace / "prt" / f"{get_model_name(test.name, 'prt')}.trk.csv"
    pls = pd.read_csv(trk)

    if backward:
        meets, misses = 2, 1  # release points
        well, status, last = injection, WEAK_SOURCE, 1
    else:
        meets, misses = 1, 2
        well, status, last = extraction, WEAK_SINK, ncol

    if track_weaksource:
        # Only weak-source events should be reported when track_weaksource alone is set
        assert (pls.ireason == get_ireason_code("WEAKSINK")).all()
        assert list(zip(pls.irpt, pls.icell)) == [(meets, well)]
        return

    ends = pls.groupby("irpt").last()
    assert tuple(ends.loc[misses, ["icell", "istatus"]]) == (last, NO_EXITS)
    expected = (well, status) if stop else (last, NO_EXITS)
    assert tuple(ends.loc[meets, ["icell", "istatus"]]) == expected

    events = pls[pls.ireason == get_ireason_code("WEAKSINK")]
    passed = list(zip(events.irpt, events.icell))
    assert passed == ([] if stop else [(meets, well)])


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
        xfail=[False, cases[case][-1] is not None],
    )
    test.run()
