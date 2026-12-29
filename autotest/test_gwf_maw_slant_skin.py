"""
Test the slant skin of the multi-aquifer well package, which SCREEN_GEOMETRY
turns on for non-vertical connections with NON_VERTICAL_WELLS.

A well pumps from the center cell of one confined layer with constant heads on
its edges. With the options, the saturated conductance of a non-vertical THIEM
connection is 1 / (Thiem + Sg / (2 pi Kh b)), where Sg is the slant pseudo-skin
of Besson (1990) for the thickness and length of the well's run of slanted
connections, and a CUMULATIVE connection adds the skin loss divided by L / dz.
Sg is calculated here with the isotropic form (eq. 23) in the transformed
medium (eqs. 24 to 30 and 35). The flow from the cell is checked against that
conductance and the simulated well and cell heads.

Cases:
  - slant_iso    : THIEM at 60 degrees, Kz = Kh, and a slanted MEAN well,
                   which keeps the scaling by L / dz.
  - slant_aniso  : THIEM at 60 degrees, Kz = Kh / 10.
  - slant_connlen: THIEM at 45 degrees with a connection length of twice the
                   cell thickness, which sets the slant to 60 degrees.
  - slant_cumul  : CUMULATIVE at 60 degrees, Kz = Kh / 10.
  - slant_layers : slant_aniso with the layer split into four; each connection
                   has its share, b / 20 m, of the slant_aniso conductance.
  - slant_none   : THIEM at 60 degrees without SCREEN_GEOMETRY; the
                   conductance is scaled by L / dz.
  - slant_k22    : THIEM at 60 degrees, K22 = K11 / 4; a warning is written.
  - slant_angle2 : THIEM at 60 degrees, ANGLE2 of 10 degrees; a warning is
                   written and the conductance is unchanged.
  - slant_angle3 : the same with ANGLE3 of 10 degrees.
  - slant_short  : a connection length less than the cell thickness is an
                   error (xfail).
  - slant_negative: a run much longer than the cell is wide gives a negative
                   conductance, which is an error (xfail).
"""

import os
import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "slant_iso",
    "slant_aniso",
    "slant_connlen",
    "slant_cumul",
    "slant_layers",
    "slant_none",
    "slant_k22",
    "slant_angle2",
    "slant_angle3",
    "slant_short",
    "slant_negative",
]

# grid: one 20 m confined layer; the well is in the center cell
nrow = ncol = 11
delr = 100.0
iwell = nrow // 2
top, bot = 0.0, -20.0
thick = top - bot
hbound = 10.0

# well properties
radius = 0.1
rate = -500.0
hks, sradius = 1.0, 0.3

# case properties: (k11, k22, k33, conductance equation, angle, connection
# length or None)
props = {
    "slant_iso": (10.0, 10.0, 10.0, "THIEM", 60.0, None),
    "slant_aniso": (10.0, 10.0, 1.0, "THIEM", 60.0, None),
    "slant_connlen": (10.0, 10.0, 1.0, "THIEM", 45.0, 2.0 * thick),
    "slant_cumul": (10.0, 10.0, 1.0, "CUMULATIVE", 60.0, None),
    "slant_layers": (10.0, 10.0, 1.0, "THIEM", 60.0, None),
    "slant_none": (10.0, 10.0, 1.0, "THIEM", 60.0, None),
    "slant_k22": (10.0, 2.5, 1.0, "THIEM", 60.0, None),
    "slant_angle2": (10.0, 10.0, 1.0, "THIEM", 60.0, None),
    "slant_angle3": (10.0, 10.0, 1.0, "THIEM", 60.0, None),
    "slant_short": (10.0, 10.0, 1.0, "THIEM", 45.0, 0.5 * thick),
    "slant_negative": (10.0, 10.0, 10.0, "THIEM", 45.0, 12.0 * thick),
}

# layers of the layered case
nlay_layers = 4

# tilt of the conductivity ellipsoid (ANGLE2, ANGLE3) in the tilted cases
tilts = {"slant_angle2": (10.0, 0.0), "slant_angle3": (0.0, 10.0)}


def slant_skin(h, lw, rw, kh, kv):
    """Return the slant pseudo-skin of Besson (1990), from eq. 23 in the
    transformed medium."""
    alpha = np.sqrt(kh / kv)
    cos_theta = h / lw
    gamma = np.sqrt(cos_theta**2 + (1.0 - cos_theta**2) / alpha**2)
    ht = alpha ** (2.0 / 3.0) * h
    lt = alpha ** (2.0 / 3.0) * gamma * lw
    rwv = rw / alpha ** (1.0 / 3.0)
    rwt = rwv * (1.0 + 1.0 / gamma) / 2.0
    s23 = np.log(4.0 * rwt / lt) + ht / lt * np.log(np.sqrt(lt * ht) / (4.0 * rwt))
    return np.log(rwv / rwt) + s23


def screen_length(angle, connlen):
    """Return the in-cell screen length MAW uses to scale the conductance."""
    if connlen is not None:
        return connlen
    omega = np.radians(angle)
    return (thick - 2.0 * radius * np.sin(omega)) / np.cos(omega)


def expected_conductance(name):
    k11, k22, k33, condeqn, angle, connlen = props[name]
    kh = np.sqrt(k11 * k22)
    t2pi = 2.0 * np.pi * kh * thick
    re = np.sqrt(delr * delr / (8.0 * np.pi))
    lc = np.log(re / radius) / t2pi
    lw = screen_length(angle, connlen)
    lskin = 0.0
    if condeqn == "CUMULATIVE":
        lskin = (kh / hks - 1.0) * np.log(sradius / radius) / t2pi
    if name == "slant_none":
        return lw / thick / (lc + lskin)
    if connlen is None:
        lslant = thick / np.cos(np.radians(angle))
    else:
        lslant = connlen
    lc += slant_skin(thick, lslant, radius, kh, k33) / t2pi
    return 1.0 / (lc + lskin * thick / lw)


def build_models(idx, test):
    name = cases[idx]
    k11, k22, k33, condeqn, angle, connlen = props[name]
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
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    nlay = nlay_layers if name == "slant_layers" else 1
    botm = [top - thick * (k + 1) / nlay for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hbound)
    # NPF requires ANGLE1 with ANGLE2 and ANGLE3
    angle1, angle2, angle3 = None, None, None
    if name in tilts:
        angle1 = 0.0
        angle2, angle3 = tilts[name]
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=0,
        k=k11,
        k22=k22,
        k33=k33,
        angle1=angle1,
        angle2=angle2,
        angle3=angle3,
    )
    chd = [
        [(k, i, j), hbound]
        for k in range(nlay)
        for i in range(nrow)
        for j in range(ncol)
        if i in (0, nrow - 1) or j in (0, ncol - 1)
    ]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    cells = [(k, iwell, iwell) for k in range(nlay)]
    tops = [top] + botm[:-1]
    packagedata = [[0, radius, bot, hbound, condeqn, nlay]]
    connectiondata = [
        [0, k, cells[k], tops[k], botm[k], hks, sradius] for k in range(nlay)
    ]
    angledata = [
        [0, k, angle] if connlen is None else [0, k, angle, connlen]
        for k in range(nlay)
    ]
    perioddata = [[0, "rate", rate]]
    if name == "slant_iso":
        # a slanted MEAN well in another cell
        cells.append((0, iwell, iwell - 2))
        packagedata.append([1, radius, bot, hbound, "MEAN", 1])
        connectiondata.append([1, 0, cells[1], top, bot, hks, sradius])
        angledata.append([1, 0, angle])
        perioddata.append([1, "rate", rate / 10.0])
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        non_vertical_wells=True,
        screen_geometry=name != "slant_none",
        packagedata=packagedata,
        connectiondata=connectiondata,
        angledata=angledata,
        perioddata={0: perioddata},
    )
    nwell = len(packagedata)
    obs = [(f"h{i + 1}", "head", i + 1) for i in range(nwell)]
    obs += [(f"q{k + 1}", "maw", 1, k + 1) for k in range(nlay)]
    if name == "slant_iso":
        obs.append(("qmean", "maw", 2, 1))
    maw.obs.initialize(continuous={(f"{name}.maw.obs.bin", "binary"): obs})
    gobs = [(f"hc{i + 1}", "head", c) for i, c in enumerate(cells)]
    flopy.mf6.ModflowUtlobs(gwf, continuous={(f"{name}.gwf.obs.bin", "binary"): gobs})
    return sim, None


def list_text(ws):
    with open(os.path.join(ws, "mfsim.lst")) as f:
        # messages are wrapped, so the line breaks are removed first
        return " ".join(f.read().split())


def check_output(idx, test):
    name = cases[idx]
    text = list_text(test.workspace)

    if name == "slant_short":
        assert re.search(
            r"The connection length of maw well 1 connection 1 \(10\.0+\) is "
            r"less than the vertical screen extent \(20\.0+\)",
            text,
        ), "missing error: connection length less than the screen extent"
        return
    if name == "slant_negative":
        assert re.search(
            r"Invalid calculated negative conductance \(.*\) for maw well 1 "
            r"connection 1\. The negative slant skin exceeds the other losses",
            text,
        ), "missing error: negative conductance from the slant skin"
        return

    warned = re.search(r"The slant skin of (\d+) non-vertical connections", text)
    if name in ("slant_k22", "slant_angle2", "slant_angle3"):
        assert warned is not None and int(warned.group(1)) == 1, "no warning"
    else:
        assert warned is None, "unexpected slant skin warning"

    ws = test.workspace
    maw = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True).get_data()
    gwf = flopy.utils.Mf6Obs(ws / f"{name}.gwf.obs.bin", isBinary=True).get_data()
    if name == "slant_layers":
        # each connection has its share of the one-layer conductance
        nlay = nlay_layers
        c = expected_conductance("slant_aniso") / nlay
    else:
        nlay = 1
        c = expected_conductance(name)
    for k in range(nlay):
        q = maw[f"Q{k + 1}"][-1]
        qexp = c * (gwf[f"HC{k + 1}"][-1] - maw["H1"][-1])
        assert abs(qexp) > 1.0, f"flow is too small ({qexp})"
        assert np.isclose(q, qexp, rtol=1e-6), (
            f"connection {k + 1} flow {q}, expected {qexp}"
        )

    if name == "slant_iso":
        # the MEAN well keeps its conductance over the screen scaled by L / dz
        ravg = 0.5 * (radius + sradius)
        lw = screen_length(props[name][4], None)
        cmean = hks * 2.0 * np.pi * ravg * thick / (sradius - radius) * lw / thick
        qmean = cmean * (gwf["HC2"][-1] - maw["H2"][-1])
        assert np.isclose(maw["QMEAN"][-1], qmean, rtol=1e-6), (
            f"MEAN flow {maw['QMEAN'][-1]}, expected {qmean}"
        )


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=name in ("slant_short", "slant_negative"),
    )
    test.run()
