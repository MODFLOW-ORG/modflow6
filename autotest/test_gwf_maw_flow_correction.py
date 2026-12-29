"""
Test FLOW_CORRECTION of the multi-aquifer well package.

A MEAN well with a constant head is screened from -2 to -6 m in the center
cell of one 20 m layer. The cell head is set by constant heads on the
surrounding cells and a high hydraulic conductivity. With the correction, both
heads are limited to the screen bottom, so the connection flow is
C sat (max(hcell, sbot) - max(hwell, sbot)), and there is no flow when both
heads are below the screen bottom (issue #3351). The saturation sat is one in
a confined cell.

Cases (confined cell, convertible cell with suffix _cv):
  - fcorr_above : cell head above the screen bottom, well head below it; water
                  flows into the well.
  - fcorr_gwf   : both heads below the screen bottom, cell head higher; no flow.
  - fcorr_maw   : both heads below the screen bottom, well head higher; no flow
                  (confined only).
  - fcorr_wellup: cell head below the screen bottom, well head above it; water
                  flows out of the well (convertible only).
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
    "fcorr_wellup": (-8.0, -4.0),
}
confined_cases = ["fcorr_above", "fcorr_gwf", "fcorr_maw"]
convertible_cases = ["fcorr_above_cv", "fcorr_gwf_cv", "fcorr_wellup_cv"]
cases = confined_cases + convertible_cases
cases += [f"{name}_nr" for name in cases]

# grid: one layer, the well in the center cell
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

# tolerance of the flow, as a fraction of the conductance
qatol = 1e-5


def mean_conductance():
    ravg = 0.5 * (radius + sradius)
    return hks * 2.0 * np.pi * ravg * (stop - sbot) / (sradius - radius)


def saturation(hcell, hwell, convertible, newton):
    """Saturation of the connection, as calculated by the MAW package."""
    if not convertible:
        return 1.0
    if newton:
        h = max(max(hcell, hwell), sbot)
    else:
        h = 0.5 * (max(hcell, sbot) + max(hwell, sbot))
    return min(max((h - sbot) / (stop - sbot), 0.0), 1.0)


def case_options(name):
    newton = name.endswith("_nr")
    base = name.removesuffix("_nr")
    convertible = base.endswith("_cv")
    base = base.removesuffix("_cv")
    return base, convertible, newton


def build_models(idx, test):
    name = cases[idx]
    base, convertible, newton = case_options(name)
    hcell, hwell = heads[base]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        rcloserecord=1e-8,
        linear_acceleration="bicgstab",
    )
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname="gwf", newtonoptions="newton" if newton else None
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=bot
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hcell)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1 if convertible else 0, k=k)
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
    base, convertible, newton = case_options(name)
    ws = test.workspace
    maw = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True).get_data()
    gwf = flopy.utils.Mf6Obs(ws / f"{name}.gwf.obs.bin", isBinary=True).get_data()
    hwell, q, hcell = maw["H"][-1], maw["Q"][-1], gwf["HC"][-1]
    if base == "fcorr_above":
        assert hcell > sbot > hwell, f"cell head {hcell}, well head {hwell}"
    elif base == "fcorr_wellup":
        assert hwell > sbot > hcell, f"cell head {hcell}, well head {hwell}"
    else:
        assert max(hcell, hwell) < sbot, f"cell head {hcell}, well head {hwell}"
    c = mean_conductance()
    sat = saturation(hcell, hwell, convertible, newton)
    qexp = c * sat * (max(hcell, sbot) - max(hwell, sbot))
    assert np.isclose(q, qexp, rtol=1e-6, atol=qatol * c), f"flow {q}, expected {qexp}"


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
