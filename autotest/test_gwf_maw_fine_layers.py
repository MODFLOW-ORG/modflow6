"""
Test that a multi-aquifer well with full screens gives the same well head and
flow split when each aquifer is one layer or is split into thin layers.

A well is open over the full thickness of two confined aquifers separated by a
confining unit that passes almost no water. The same aquifers are simulated as
one layer each (coarse model) and as thin layers (fine model), in one
simulation. With full screens the saturated conductance of every conductance
equation is proportional to the screened thickness, and the flow in each
aquifer is horizontal, so the conductances of the thin layers add up to the
conductance of the aquifer. This is the full-screen case of the partial
penetration tests and catches changes to the current behavior.

Cases:
  - thiem-pump : THIEM, the well pumps both aquifers.
  - thiem-idle : THIEM, the well does not pump, and water flows up the well
                 from the lower aquifer, which has the higher head.
  - cumul-pump : CUMULATIVE (Thiem and skin), the well pumps.
  - skin-pump  : SKIN, the well pumps.
  - mean-pump  : MEAN, the well pumps.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["thiem-pump", "thiem-idle", "cumul-pump", "skin-pump", "mean-pump"]
condeqns = {"thiem": "THIEM", "cumul": "CUMULATIVE", "skin": "SKIN", "mean": "MEAN"}

# grid: the well is in the center cell
nrow = ncol = 21
delr = 10.0
iwell = nrow // 2

# layering: (thickness, aquifer or confining unit, number of fine layers)
units = [(20.0, "upper", 4), (5.0, "confining", 1), (30.0, "lower", 6)]
top = 0.0

# horizontal and vertical hydraulic conductivity of each unit; the aquifers
# differ so that the flow split depends on the conductances
kh = {"upper": 10.0, "confining": 1.0e-6, "lower": 4.0}
kv = {"upper": 1.0, "confining": 1.0e-8, "lower": 0.4}

# well properties
radius, sradius, hk_skin = 0.1, 0.3, 2.0
rate = -1000.0

# boundary heads (upper, lower) for each kind of case
heads = {"pump": (10.0, 11.0), "idle": (10.0, 12.0)}


def layering(fine):
    """Return the layer bottoms, the unit of each layer, and the layer tops."""
    botm, unit = [], []
    z = top
    for thick, name, nsub in units:
        n = nsub if fine else 1
        for _ in range(n):
            z -= thick / n
            botm.append(z)
            unit.append(name)
    tops = [top] + botm[:-1]
    return botm, unit, tops


def add_model(sim, name, fine, condeqn, kind):
    botm, unit, tops = layering(fine)
    nlay = len(botm)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    hup, hlow = heads[kind]
    strt = [hup if u == "upper" else hlow for u in unit]
    flopy.mf6.ModflowGwfic(gwf, strt=[np.full((nrow, ncol), h) for h in strt])
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=0, k=[kh[u] for u in unit], k33=[kv[u] for u in unit]
    )

    # constant heads on the edges of the aquifer layers
    chd = []
    for lay, u in enumerate(unit):
        if u == "confining":
            continue
        h = hup if u == "upper" else hlow
        for i in range(nrow):
            for j in range(ncol):
                if i in (0, nrow - 1) or j in (0, ncol - 1):
                    chd.append([(lay, i, j), h])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    # the well is open over the full thickness of every aquifer layer
    conns = [lay for lay, u in enumerate(unit) if u != "confining"]
    connectiondata = [
        [0, icon, (lay, iwell, iwell), tops[lay], botm[lay], hk_skin, sradius]
        for icon, lay in enumerate(conns)
    ]
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        packagedata=[[0, radius, botm[-1], strt[0], condeqn, len(conns)]],
        connectiondata=connectiondata,
        perioddata={0: [[0, "rate", rate if kind == "pump" else 0.0]]},
    )
    obs = [("head", "head", 1)]
    obs += [(f"q{icon + 1}", "maw", 1, icon + 1) for icon in range(len(conns))]
    maw.obs.initialize(continuous={(f"{name}.maw.obs.bin", "binary"): obs})
    return [unit[lay] for lay in conns]


def build_models(idx, test):
    name = cases[idx]
    eqn, kind = name.split("-")
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        rcloserecord=1e-8,
        inner_maximum=200,
        linear_acceleration="BICGSTAB",
    )
    add_model(sim, "coarse", False, condeqns[eqn], kind)
    add_model(sim, "fine", True, condeqns[eqn], kind)
    return sim, None


def aquifer_flows(ws, name, fine):
    """Return the well head and the flow from the well to each aquifer."""
    _, unit, _ = layering(fine)
    conn_unit = [u for u in unit if u != "confining"]
    obs = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True)
    data = obs.get_data()
    flows = {"upper": 0.0, "lower": 0.0}
    for icon, u in enumerate(conn_unit):
        flows[u] += data[f"Q{icon + 1}"][-1]
    return data["HEAD"][-1], flows


def check_output(idx, test):
    name = cases[idx]
    _, kind = name.split("-")
    hc, qc = aquifer_flows(test.workspace, "coarse", False)
    hf, qf = aquifer_flows(test.workspace, "fine", True)

    # the well head, as a drawdown from the upper boundary head
    h0 = heads[kind][0]
    assert np.isclose(hf - h0, hc - h0, rtol=1e-6), f"well head: fine {hf}, coarse {hc}"

    # the flow to each aquifer; for the idle well the flows are equal and
    # opposite, so the scale is the flow to the upper aquifer
    scale = abs(qc["upper"])
    assert scale > 1.0, f"flow to the upper aquifer is too small ({scale})"
    for u in ("upper", "lower"):
        assert np.isclose(qf[u], qc[u], rtol=0, atol=1e-6 * scale), (
            f"{u} aquifer flow: fine {qf[u]}, coarse {qc[u]}"
        )
    if kind == "idle":
        assert abs(qc["upper"] + qc["lower"]) < 1e-6 * scale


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
