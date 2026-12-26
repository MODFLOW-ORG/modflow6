"""
Test FLOW_CORRECTION of the multi-aquifer well package in a confined cell.

A MEAN well with a constant head is screened from -2 to -6 m in the center
cell of one confined 20 m layer. The cell head is set by constant heads on the
surrounding cells and a high hydraulic conductivity. With the correction, both
heads are limited to the screen bottom, so the connection flow is
C (max(hcell, sbot) - max(hwell, sbot)), and there is no flow when both heads
are below the screen bottom (issue #3351).

Cases:
  - fcorr_above : cell head above the screen bottom, well head below it; water
                  flows into the well.
  - fcorr_gwf   : both heads below the screen bottom, cell head higher; no flow.
  - fcorr_maw   : both heads below the screen bottom, well head higher; no flow.
  - the same cases with the Newton formulation (suffix _nr).
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

# (cell head, well head) of each case
heads = {
    "fcorr_above": (-4.0, -10.0),
    "fcorr_gwf": (-8.0, -10.0),
    "fcorr_maw": (-9.0, -7.0),
}
cases = list(heads) + [f"{name}_nr" for name in heads]

# grid: one confined layer, the well in the center cell
nrow = ncol = 3
delr = 10.0
top = 0.0
bot = -20.0
k = 1000.0

# well properties
radius = 0.1
sradius = 0.2
hks = 1.0
stop = -2.0
sbot = -6.0

# bound of the flow when both heads are below the screen bottom, as a
# fraction of the conductance
qzero_max = 1e-5


def mean_conductance():
    ravg = 0.5 * (radius + sradius)
    return hks * 2.0 * np.pi * ravg * (stop - sbot) / (sradius - radius)


def build_models(idx, test):
    name = cases[idx]
    hcell, hwell = heads[name.removesuffix("_nr")]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        rcloserecord=1e-8,
        linear_acceleration="bicgstab",
    )
    newton = "newton" if name.endswith("_nr") else None
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions=newton)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=bot
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hcell)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    chd = []
    for i in range(nrow):
        for j in range(ncol):
            if (i, j) != (1, 1):
                chd.append([(0, i, j), hcell])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        flow_correction=True,
        packagedata=[[0, radius, bot, hwell, "MEAN", 1]],
        connectiondata=[[0, 0, (0, 1, 1), stop, sbot, hks, sradius]],
        perioddata={0: [[0, "status", "constant"], [0, "well_head", hwell]]},
    )
    maw.obs.initialize(
        continuous={
            (f"{name}.maw.obs.bin", "binary"): [
                ("h", "head", 1),
                ("q", "maw", 1, 1),
            ]
        },
    )
    flopy.mf6.ModflowUtlobs(
        gwf, continuous={(f"{name}.gwf.obs.bin", "binary"): [("hc", "head", (0, 1, 1))]}
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    ws = test.workspace
    maw = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True).get_data()
    gwf = flopy.utils.Mf6Obs(ws / f"{name}.gwf.obs.bin", isBinary=True).get_data()
    hwell, q, hcell = maw["H"][-1], maw["Q"][-1], gwf["HC"][-1]
    c = mean_conductance()
    if name.startswith("fcorr_above"):
        assert hcell > sbot > hwell, f"cell head {hcell}, well head {hwell}"
        qexp = c * (hcell - sbot)
        assert q > 0.0, f"flow {q} is not into the well"
        assert np.isclose(q, qexp, rtol=1e-6), f"flow {q}, expected {qexp}"
    else:
        assert max(hcell, hwell) < sbot, f"cell head {hcell}, well head {hwell}"
        assert abs(q) < qzero_max * c, f"flow {q}, expected no flow"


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
