"""
Test the plan angles of non-vertical multi-aquifer well connections (the
PLAN_ANGLES option and PLANANGLEDATA block).

A well pumps from the center cell of one confined layer with constant heads on
its edges, as in test_gwf_maw_slant_skin.py. With SCREEN_GEOMETRY, the slant
skin of a connection with a plan angle uses Kh = sqrt(K11 K22) and a run length
whose horizontal span is stretched by f, where
f**2 = cos(psi)**2 sqrt(K22 / K11) + sin(psi)**2 sqrt(K11 / K22) and psi is the
plan angle minus ANGLE1. The flow from the cell is checked against that
conductance and the simulated well and cell heads.

Cases:
  - plan_noblock  : PLAN_ANGLES without the block in a K11 != K22 cell; the
                    conductance is that without a direction, with a note and
                    the anisotropy warning.
  - plan_k11      : a 60 degree slant along K11, K11 = 4 K22.
  - plan_k22      : the same along K22.
  - plan_angle1   : ANGLE1 of 30 degrees and a plan angle of 75 degrees, so
                    the slant is 45 degrees from K11.
  - plan_run      : two layers, with a run of two connections whose plan
                    angles are along K22 and along K11; each connection has
                    its share of the run conductance.
  - plan_iso      : K11 = K22 with a plan angle; the conductance is that
                    without a direction.
  - plan_vertical : a plan angle for a vertical connection is not used, with a
                    note; the vertical well has the Thiem conductance.
  - plan_reach    : a screen that spans more than the cell width along its
                    plan angle but less than the cell diagonal gives a warning;
                    the same screen at 45 degrees does not. SCREEN_GEOMETRY is
                    off because the check does not depend on it.
  - plan_xy       : screen top locations (SCRN_X, SCRN_Y) for six wells: a
                    screen in its cell, one whose bottom leaves the cell, one
                    whose top is outside the cell, one whose top is on the
                    cell edge, and two along +y, one whose bottom leaves the
                    cell; a warning for the second, third, and fifth.
  - plan_nooption : the block without PLAN_ANGLES is an error (xfail).
  - plan_nonvert  : PLAN_ANGLES without NON_VERTICAL_WELLS is an error (xfail).
  - plan_twice    : a connection listed twice is an error (xfail).
  - plan_xy_half  : SCRN_X without SCRN_Y is an error (xfail).
"""

import os
import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "plan_noblock",
    "plan_k11",
    "plan_k22",
    "plan_angle1",
    "plan_run",
    "plan_iso",
    "plan_vertical",
    "plan_reach",
    "plan_nooption",
    "plan_nonvert",
    "plan_xy",
    "plan_twice",
    "plan_xy_half",
]
xfail_cases = ("plan_nooption", "plan_nonvert", "plan_twice", "plan_xy_half")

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
angle = 60.0

# case properties: (k11, k22, angle1 or None, plan angle or None); plan_run
# has a plan angle for each connection
props = {
    "plan_noblock": (10.0, 2.5, None, None),
    "plan_k11": (10.0, 2.5, None, 0.0),
    "plan_k22": (10.0, 2.5, None, 90.0),
    "plan_angle1": (10.0, 2.5, 30.0, 75.0),
    "plan_run": (10.0, 2.5, None, (90.0, 0.0)),
    "plan_iso": (10.0, 10.0, None, 45.0),
    "plan_vertical": (10.0, 10.0, None, 45.0),
    "plan_reach": (10.0, 10.0, None, 0.0),
    "plan_xy": (10.0, 10.0, None, 0.0),
    "plan_xy_half": (10.0, 10.0, None, 0.0),
    "plan_nooption": (10.0, 2.5, None, 0.0),
    "plan_nonvert": (10.0, 2.5, None, 0.0),
    "plan_twice": (10.0, 2.5, None, 0.0),
}
k33 = 1.0

# the plan_reach connection spans 120 m, more than the 100 m cell width along
# x and less than the 141 m diagonal
reach_angle = 80.0
reach_span = 120.0

# plan_xy: (row, column, screen top x and y, plan angle) of each well, with a
# screen that spans 60 m; the cells span x 500-600, 200-300, 800-900, and
# 500-600 m for the rest, and y 500-600 m for the first three, then 700-800,
# 300-400, and 100-200 m
xy_span = 60.0
xy_wells = [
    (iwell, 5, 510.0, 550.0, 0.0),
    (iwell, 2, 210.0, 550.0, 180.0),
    (iwell, 8, 50.0, 50.0, 0.0),
    (3, 5, 600.0, 750.0, 180.0),
    (7, 5, 550.0, 390.0, 90.0),
    (9, 5, 550.0, 110.0, 90.0),
]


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


def stretch(k11, k22, psi):
    """Return the factor that scales the horizontal span of a connection."""
    kg = np.sqrt(k11 * k22)
    return np.sqrt(np.cos(psi) ** 2 * kg / k11 + np.sin(psi) ** 2 * kg / k22)


def stretched_length(dz, k11, k22, angle1, plan):
    """Return the length of a connection with its span stretched."""
    lslant = dz / np.cos(np.radians(angle))
    if plan is None or k11 == k22:
        return lslant
    psi = np.radians(plan - (angle1 or 0.0))
    span = np.sqrt(lslant**2 - dz**2) * stretch(k11, k22, psi)
    return np.sqrt(dz**2 + span**2)


def expected_conductance(name):
    """Return the conductance of the run of connections."""
    k11, k22, angle1, plan = props[name]
    kh = np.sqrt(k11 * k22)
    t2pi = 2.0 * np.pi * kh * thick
    re_ = np.sqrt(delr * delr / (8.0 * np.pi))
    lc = np.log(re_ / radius) / t2pi
    if name == "plan_run":
        dz = thick / len(plan)
        lslant = sum(stretched_length(dz, k11, k22, angle1, p) for p in plan)
    else:
        lslant = stretched_length(thick, k11, k22, angle1, plan)
    lc += slant_skin(thick, lslant, radius, kh, k33) / t2pi
    return 1.0 / lc


def build_models(idx, test):
    name = cases[idx]
    k11, k22, angle1, plan = props[name]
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
    nlay = 2 if name == "plan_run" else 1
    botm = [top - thick * (k + 1) / nlay for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hbound)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k11, k22=k22, k33=k33, angle1=angle1)
    chd = [
        [(k, i, j), hbound]
        for k in range(nlay)
        for i in range(nrow)
        for j in range(ncol)
        if i in (0, nrow - 1) or j in (0, ncol - 1)
    ]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    cells = [(0, iwell, iwell)]
    packagedata = [[0, radius, bot, hbound, "THIEM", 1]]
    connectiondata = [[0, 0, cells[0], top, bot, 0.0, 0.0]]
    if name == "plan_reach":
        connlen = reach_span / np.sin(np.radians(reach_angle))
        angledata = [[0, 0, reach_angle, connlen]]
        # the same screen at 45 degrees fits within the cell
        cells.append((0, iwell, iwell - 3))
        packagedata.append([1, radius, bot, hbound, "THIEM", 1])
        connectiondata.append([1, 0, cells[1], top, bot, 0.0, 0.0])
        angledata.append([1, 0, reach_angle, connlen])
    elif name in ("plan_xy", "plan_xy_half"):
        connlen = xy_span / np.sin(np.radians(reach_angle))
        cells, packagedata, connectiondata, angledata = [], [], [], []
        for iw, (i, j, *_) in enumerate(xy_wells):
            cells.append((0, i, j))
            packagedata.append([iw, radius, bot, hbound, "THIEM", 1])
            connectiondata.append([iw, 0, cells[iw], top, bot, 0.0, 0.0])
            angledata.append([iw, 0, reach_angle, connlen])
    elif name == "plan_run":
        # a run of two connections, one in each layer
        cells.append((1, iwell, iwell))
        packagedata = [[0, radius, bot, hbound, "THIEM", 2]]
        connectiondata = [
            [0, k, cells[k], botm[k] + thick / nlay, botm[k], 0.0, 0.0]
            for k in range(nlay)
        ]
        angledata = [[0, k, angle] for k in range(nlay)]
    else:
        angledata = [[0, 0, angle]]
    planangledata = None
    if name == "plan_run":
        planangledata = [[0, k, p] for k, p in enumerate(plan)]
    elif name == "plan_xy":
        planangledata = [
            [iw, 0, p, x, y] for iw, (_, _, x, y, p) in enumerate(xy_wells)
        ]
    elif name == "plan_xy_half":
        planangledata = [[0, 0, plan, xy_wells[0][2]]]
    elif plan is not None:
        planangledata = [[0, 0, plan]]
    if name == "plan_twice":
        planangledata.append([0, 0, plan])
    perioddata = [[0, "rate", rate]]
    if name == "plan_reach":
        planangledata.append([1, 0, 45.0])
        perioddata.append([1, "rate", rate / 10.0])
    if name in ("plan_xy", "plan_xy_half"):
        perioddata += [[iw, "rate", rate / 10.0] for iw in range(1, len(xy_wells))]
    if name == "plan_vertical":
        # a vertical well in another cell with a plan angle
        cells.append((0, iwell, iwell - 2))
        packagedata.append([1, radius, bot, hbound, "THIEM", 1])
        connectiondata.append([1, 0, cells[1], top, bot, 0.0, 0.0])
        planangledata.append([1, 0, plan])
        perioddata.append([1, "rate", rate / 10.0])
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        non_vertical_wells=name != "plan_nonvert",
        screen_geometry=name not in ("plan_reach", "plan_xy", "plan_xy_half"),
        plan_angles=name != "plan_nooption",
        packagedata=packagedata,
        connectiondata=connectiondata,
        angledata=angledata if name != "plan_nonvert" else None,
        planangledata=planangledata,
        perioddata={0: perioddata},
    )
    obs = [("h1", "head", 1), ("q1", "maw", 1, 1)]
    gobs = [("hc1", "head", cells[0])]
    if name == "plan_vertical":
        obs += [("h2", "head", 2), ("q2", "maw", 2, 1)]
        gobs.append(("hc2", "head", cells[1]))
    if name == "plan_run":
        obs.append(("q1b", "maw", 1, 2))
        gobs.append(("hc1b", "head", cells[1]))
    maw.obs.initialize(continuous={(f"{name}.maw.obs.bin", "binary"): obs})
    flopy.mf6.ModflowUtlobs(gwf, continuous={(f"{name}.gwf.obs.bin", "binary"): gobs})
    return sim, None


def list_text(ws):
    with open(os.path.join(ws, "mfsim.lst")) as f:
        # messages are wrapped, so the line breaks are removed first
        return " ".join(f.read().split())


def check_output(idx, test):
    name = cases[idx]
    text = list_text(test.workspace)

    errors = {
        "plan_nooption": r"A PLANANGLEDATA block was specified but the "
        r"PLAN_ANGLES option was not specified",
        "plan_nonvert": r"The PLAN_ANGLES option requires the NON_VERTICAL_WELLS "
        r"option",
        "plan_twice": r"PLANANGLEDATA for maw well 1 connection 1 is specified "
        r"more than once",
        "plan_xy_half": r"SCRN_X and SCRN_Y for maw well 1 connection 1 must "
        r"both be specified",
    }
    if name in errors:
        assert re.search(errors[name], text), f"missing error: {errors[name]}"
        return

    noblock = re.search(r"but a PLANANGLEDATA block was not found", text)
    assert (noblock is not None) == (name == "plan_noblock"), "no-block note"
    vertical = re.search(r"(\d+) PLAN_ANGLE value\(s\) .* are for vertical", text)
    if name == "plan_vertical":
        assert vertical is not None and int(vertical.group(1)) == 1, "no note"
    else:
        assert vertical is None, "unexpected vertical-connection note"
    warned = re.search(r"The slant skin of (\d+) non-vertical connections", text)
    if name == "plan_noblock":
        assert warned is not None and int(warned.group(1)) == 1, "no warning"
    else:
        assert warned is None, "unexpected slant skin warning"
    reach = re.findall(
        r"maw well (\d+) connection 1 \([^)]*\) is greater than twice the "
        r"distance from the cell center",
        text,
    )
    bottom = re.findall(
        r"The bottom of the screen of maw well (\d+) connection 1", text
    )
    toploc = re.findall(r"The top of the screen of maw well (\d+) connection 1", text)
    if name == "plan_xy":
        assert not reach, "unexpected centered extent warning"
        assert bottom == ["2", "5"], f"screen bottom warnings {bottom}"
        assert toploc == ["3"], f"screen top warnings {toploc}"
        return
    assert not bottom and not toploc, "unexpected screen location warning"
    if name == "plan_reach":
        assert reach == ["1"], f"plan angle extent warnings {reach}"
        return
    assert not reach, "unexpected plan angle extent warning"

    # a slant along the lower-K direction has the larger conductance
    if name in ("plan_k11", "plan_k22"):
        c11, c22, c0 = (
            expected_conductance(n) for n in ("plan_k11", "plan_k22", "plan_noblock")
        )
        assert c11 < c0 < c22, f"conductance order {c11}, {c0}, {c22}"

    ws = test.workspace
    maw = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True).get_data()
    gwf = flopy.utils.Mf6Obs(ws / f"{name}.gwf.obs.bin", isBinary=True).get_data()
    c = expected_conductance(name)
    conns = [("Q1", "HC1")]
    if name == "plan_run":
        # each connection has its share, b / 20 m, of the run conductance
        c /= 2.0
        conns.append(("Q1B", "HC1B"))
    for qname, hname in conns:
        q = maw[qname][-1]
        qexp = c * (gwf[hname][-1] - maw["H1"][-1])
        assert abs(qexp) > 1.0, f"flow is too small ({qexp})"
        assert np.isclose(q, qexp, rtol=1e-6), f"{qname} flow {q}, expected {qexp}"

    if name == "plan_vertical":
        kh = props[name][0]
        re_ = np.sqrt(delr * delr / (8.0 * np.pi))
        c = 2.0 * np.pi * kh * thick / np.log(re_ / radius)
        qexp = c * (gwf["HC2"][-1] - maw["H2"][-1])
        assert np.isclose(maw["Q2"][-1], qexp, rtol=1e-6), (
            f"vertical well flow {maw['Q2'][-1]}, expected {qexp}"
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
        xfail=name in xfail_cases,
    )
    test.run()
