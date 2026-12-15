"""
Compare backward tracks with an exact solution.

A confined strip of thickness H and porosity n has no flow at x = 0 and
uniform recharge N, which enters through the top. A particle moves at
vx = Nx / (nH) and vz = -Nz / (nH). So tracked backward from (x0, z0),

    x = x0 exp(-I),  z = z0 exp(I),

where I is the integral of N / (nH) over the time tracked. It reaches
the top, where it stops, when I = ln(H / z0), at x = x0 z0 / H.

The recharge rate differs in the two stress periods. Of the particles
released at the end, one reaches the top in the second period, another
in the first, and the last does not reach it.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "bka"
cases = [simname]

ncol, delr, height = 10, 10.0, 10.0
porosity = 0.1
periods = [(1000.0, 3, 1.5), (200.0, 4, 1.2)]
recharge = [0.002, 0.005]
x0 = 83.0
z0 = [6.0, 2.0, 0.3]

TERM_BOUNDARY, TERM_TIMEOUT = 2, 10


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(periods), perioddata=periods)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=height, botm=0.0
    )
    flopy.mf6.ModflowGwfic(gwf)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, ncol - 1), 0.0]])
    flopy.mf6.ModflowGwfrch(
        gwf,
        auxiliary=["IFLOWFACE"],
        stress_period_data={
            kper: [[(0, 0, j), rate, -1] for j in range(ncol)]
            for kper, rate in enumerate(recharge)
        },
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(
        sim,
        nper=len(periods),
        perioddata=[(perlen, nstp, 1 / mult) for perlen, nstp, mult in periods[::-1]],
    )
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=height, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        backward=True,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(z0),
        packagedata=[
            [i, (0, 0, int(x0 // delr)), x0, 0.5, z] for i, z in enumerate(z0)
        ],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    return (
        build_gwf_sim(test.name, gwf_ws, mf6),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6),
    )


def integral(t):
    """Integrate N / (nH) over time tracked, starting from the last period."""
    last = periods[-1][0]
    first_rate, last_rate = (rate / (porosity * height) for rate in recharge)
    return last_rate * np.minimum(t, last) + first_rate * np.maximum(t - last, 0.0)


def check_output(test):
    trk = pd.read_csv(
        test.workspace / "prt" / f"{get_model_name(test.name, 'prt')}.trk.csv"
    )
    z_start = trk.irpt.map(dict(enumerate(z0, start=1)))
    i = integral(trk.t.to_numpy())
    assert np.allclose(trk.x, x0 * np.exp(-i), atol=1e-4)
    assert np.allclose(trk.z, z_start * np.exp(i), atol=1e-4)

    ends = trk.groupby("irpt").last()
    assert ends.istatus.tolist() == [TERM_BOUNDARY, TERM_BOUNDARY, TERM_TIMEOUT]
    needed = np.log(height / np.array(z0))
    last = periods[-1][0]
    assert integral(ends.t.iloc[0]) < integral(last) < integral(ends.t.iloc[1])
    assert np.allclose(integral(ends.t.iloc[:2]), needed[:2], atol=1e-5)
    assert np.isclose(ends.t.iloc[2], sum(perlen for perlen, *_ in periods))


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=build_models,
        check=check_output,
        targets=targets,
        compare=None,
    )
    test.run()
