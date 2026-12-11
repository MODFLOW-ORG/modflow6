"""
Test that CSUB reports no interbed storage for an interbed in a constant-head
cell.

A row of three confined cells has a no-delay and a delay interbed in each of
the first two cells. The first cell has a constant head in both stress
periods. A well in the last cell pumps from period 1, so the interbeds in the
second cell compact. In period 2 the second cell also gets a constant head.

Checks:
  - the elastic and inelastic interbed storage rates of an interbed in a
    constant-head cell, and the flows across the top and bottom of a delay
    interbed, are zero: in both periods for the first cell, and in period 2
    for the second cell, which must not keep its period 1 values
  - the interbeds in the second cell have nonzero values in period 1, so
    the period 2 check is not trivially met
  - the model budget balances in every time step
"""

import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["csub-chd-cell"]
ncol = 3
q = -60.0
nstp = 2
storage_obs = ["elastic-csub", "inelastic-csub"]
delay_obs = ["delay-flowtop", "delay-flowbot"]
# interbed boundname: (cell, delay)
interbeds = {"nd0": (0, False), "nd1": (1, False), "d0": (0, True), "d1": (1, True)}


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(sim_name="csub", sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, nstp, 1.0), (1.0, nstp, 1.0)])
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-8,
        outer_dvclose=1e-6,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="csub")
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=0.0, botm=-20.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=-2.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            0: [[(0, 0, 0), -2.0]],
            1: [[(0, 0, 0), -2.0], [(0, 0, 1), -2.5]],
        },
    )
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, ncol - 1), q]])
    flopy.mf6.ModflowGwfoc(gwf, printrecord=[("BUDGET", "ALL")])
    csub = flopy.mf6.ModflowGwfcsub(
        gwf,
        boundnames=True,
        ninterbeds=len(interbeds),
        cg_ske_cr=1e-5,
        cg_theta=0.3,
        packagedata=[
            [i, (0, 0, j)]
            + (
                ["delay", -2.0, 0.5, 2.0, 5e-3, 1e-4, 0.3, 1e-5, 0.0]
                if delay
                else ["nodelay", -2.0, 0.5, 1.0, 5e-3, 1e-4, 0.3, 999.0, -999.0]
            )
            + [name]
            for i, (name, (j, delay)) in enumerate(interbeds.items())
        ],
        beta=0.0,
        head_based=True,
    )
    csub.obs.initialize(
        continuous={
            ("csub.obs.bin", "binary"): [
                (f"{t}-{name}", t, name)
                for name, (_, delay) in interbeds.items()
                for t in storage_obs + (delay_obs if delay else [])
            ]
        }
    )
    return sim, None


def check_output(idx, test):
    obs = flopy.utils.Mf6Obs(test.workspace / "csub.obs.bin", isBinary=True)
    data = obs.get_data()
    assert data.shape[0] == 2 * nstp
    period2 = slice(nstp, None)
    for name, (j, delay) in interbeds.items():
        names = [f"{t}-{name}".upper() for t in storage_obs]
        # interbed in a constant-head cell in both periods
        chd = slice(None) if j == 0 else period2
        for obsname in names + [f"{t}-{name}".upper() for t in delay_obs if delay]:
            v = data[obsname]
            assert np.all(v[chd] == 0.0), (obsname, v)
            if j == 1 and obsname.startswith("DELAY"):
                assert np.all(v[:nstp] != 0.0), (obsname, v)
        if j == 1:
            period1 = sum(data[n][:nstp] for n in names)
            assert np.all(period1 != 0.0), (name, period1)

    lst = (test.workspace / "csub.lst").read_text()
    discrepancy = [float(v) for v in re.findall(r"PERCENT DISCREPANCY =\s+(\S+)", lst)]
    assert len(discrepancy) == 2 * 2 * nstp
    assert np.all(np.abs(discrepancy) < 0.01), discrepancy


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
