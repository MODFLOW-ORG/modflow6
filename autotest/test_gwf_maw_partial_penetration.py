"""
Test the SCREEN_GEOMETRY option of the multi-aquifer well package.

A well pumps from the center cell of one confined layer with constant heads on
its edges. With the option, the saturated conductance of a partly screened
THIEM connection is 1 / (Thiem + Rp), where Rp is the pseudo-skin of Yildiz and
Cinar (1997, eq. A-34) divided by 2 pi Kh b, and that of a CUMULATIVE
connection is 1 / (Thiem + skin + Rp), with the skin over the screen,
(Kh / Ks - 1) ln(rs / rw) / (2 pi Kh bw). The flow from the cell is checked
against that conductance and the simulated well and cell heads, with Rp summed
here independently, and the pseudo-skin, Rp, and conductance written in the
connection table are checked too. The accuracy of the series itself is tested in
TestHGeoUtil.f90.

Cases:
  - mawpp_center : screen centered in the cell, Kz = Kh.
  - mawpp_top    : screen at the top of the cell, Kz = Kh.
  - mawpp_aniso  : screen at the top of the cell, Kz = Kh / 10.
  - mawpp_k22    : screen at the top of the cell, K22 = K11 / 4.
  - mawpp_cumul  : CUMULATIVE screen at the top of the cell, Kz = Kh / 10.
  - mawpp_full   : full screen (Thiem only), and a partly screened MEAN well,
                   which the option does not change.
  - mawpp_fcorr  : FLOW_CORRECTION with a constant well head below the kept
                   screen bottom; the flow uses the screen bottom.
  - mawpp_layer  : partial screen below a more permeable active cell that is
                   not connected to the well; the conductance is the same as
                   in one layer.
  - mawpp_skinm  : CUMULATIVE wells with 10 percent of the cell screened, a
                   7 m skin radius, a 25 m skin radius, and neither, in
                   meters; three are counted in the skin warning.
  - mawpp_skinf  : the same in feet; 7 ft is within the radius limit, so two
                   are counted.
  - mawpp_skinu  : the same without length units; meters are assumed, so
                   three are counted.
  - mawpp_errors : SPECIFIED and SKIN partial screens, a CUMULATIVE partial
                   screen with a skin K above the cell K, a slanted
                   connection, convertible and THICKSTRT cells, screens that
                   continue up or down into a connected cell, and a screen
                   outside its cell are errors (xfail).
"""

import os
import re

import flopy
import numpy as np
import pytest
from framework import TestFramework
from scipy.special import k0e, k1e

cases = [
    "mawpp_center",
    "mawpp_top",
    "mawpp_aniso",
    "mawpp_k22",
    "mawpp_cumul",
    "mawpp_full",
    "mawpp_fcorr",
    "mawpp_layer",
    "mawpp_skinm",
    "mawpp_skinf",
    "mawpp_skinu",
    "mawpp_errors",
]

# grid: one 20 m confined layer; the well is in the center cell
nrow = ncol = 11
delr = 10.0
iwell = nrow // 2
top, bot = 0.0, -20.0
hbound = 10.0

# well properties
radius = 0.1
rate = -500.0
hks, sradius = 1.0, 0.3

# case properties: (k11, k22, k33, screen top, screen bottom)
props = {
    "mawpp_center": (10.0, 10.0, 10.0, -8.0, -12.0),
    "mawpp_top": (10.0, 10.0, 10.0, 0.0, -4.0),
    "mawpp_aniso": (10.0, 10.0, 1.0, 0.0, -4.0),
    "mawpp_k22": (10.0, 2.5, 5.0, 0.0, -4.0),
    "mawpp_cumul": (10.0, 10.0, 1.0, 0.0, -4.0),
    "mawpp_full": (10.0, 10.0, 1.0, top, bot),
    "mawpp_fcorr": (10.0, 10.0, 1.0, 0.0, -4.0),
}

# skin warning cases: (column, screen bottom, skin radius, counted in meters or
# without length units, counted in feet) of each CUMULATIVE well; all screens
# start at the top of the cell
skinwells = [
    (5, -2.0, sradius, True, True),  # 10 percent screened
    (2, -8.0, 7.0, True, False),  # skin radius over 6.1 m but not over 20 ft
    (4, -8.0, 25.0, True, True),  # skin radius over 20 ft
    (8, -8.0, sradius, False, False),  # neither
]

# length units of the skin warning cases
skin_units = {"mawpp_skinm": "meters", "mawpp_skinf": "feet", "mawpp_skinu": None}

# skin K of the CUMULATIVE error well, above the cell K
hks_high = 20.0

# constant well head of the flow correction case, below the screen bottom
hfcorr = -6.0

# layered case: an unconnected 10 m layer above the screened layer, and the
# ratio of its hydraulic conductivity to that of the screened layer, so that
# using the wrong cell's K would change the conductance
layer_botm = [-10.0, -30.0]
layer_k_ratio = 100.0

# error case: (conductance equation, layer, screen top, screen bottom) of each
# well, and the cell type of the layer-2 cell of each well
errwells = [
    ("SPECIFIED", 1, -10.0, -14.0),
    ("SKIN", 1, -10.0, -14.0),
    ("CUMULATIVE", 1, -10.0, -14.0),  # skin K above the cell K
    ("THIEM", 1, -10.0, -14.0),  # slanted
    ("THIEM", 1, -10.0, -14.0),  # convertible cell
    ("THIEM", 1, -10.0, -14.0),  # THICKSTRT cell
]
# the expected error of each partly screened connection: (well, connection,
# cause), numbered as in the listing file
econd = "uses a conductance equation other than THIEM, CUMULATIVE, or MEAN"
econt = "continues into an adjacent cell connected to the well"
errmsgs = [
    (1, 1, econd),
    (2, 1, econd),
    (4, 1, "is not vertical"),
    (5, 1, "is in a convertible cell"),
    (6, 1, "is in a THICKSTRT cell"),
    (7, 2, econt),  # continues up into a full screen
    (8, 1, econt),  # continues down into a full screen
]


def pseudo_skin(hwd, hbd, hpd, nterm=2_000_000):
    """Return the pseudo-skin of one interval (Yildiz and Cinar, eq. A-34)."""
    n = np.arange(1, nterm + 1, dtype=float)
    lam = n * np.pi / hwd
    rn = np.sin(n * np.pi * (hbd + hpd)) - np.sin(n * np.pi * hbd)
    terms = k0e(lam) / (lam * k1e(lam)) * rn**2 / n**2
    return 2.0 / (np.pi**2 * hpd**2) * terms.sum()


def partial_penetration(k11, k22, k33, scrn_top, scrn_bot):
    """Return the pseudo-skin and the resistance it adds, sp / (2 pi Kh b)."""
    thick = top - bot
    kh = np.sqrt(k11 * k22)
    sp = 0.0
    if scrn_top < top or scrn_bot > bot:
        hwd = thick / radius * np.sqrt(kh / k33)
        hbd = (scrn_bot - bot) / thick
        hpd = (scrn_top - scrn_bot) / thick
        sp = pseudo_skin(hwd, hbd, hpd)
    return sp, sp / (2.0 * np.pi * kh * thick)


def thiem_conductance(k11, k22, k33, scrn_top, scrn_bot, cumulative=False):
    """Return the THIEM or CUMULATIVE conductance with the partial
    penetration loss."""
    thick = top - bot
    kh = np.sqrt(k11 * k22)
    t2pi = 2.0 * np.pi * kh * thick
    re = np.sqrt(delr * delr / (8.0 * np.pi))
    lc = np.log(re / radius) / t2pi
    if scrn_top < top or scrn_bot > bot:
        lc += partial_penetration(k11, k22, k33, scrn_top, scrn_bot)[1]
        if cumulative:
            thickw = scrn_top - scrn_bot
            lc += (
                (kh / hks - 1.0)
                * np.log(sradius / radius)
                / (2.0 * np.pi * kh * thickw)
            )
    return 1.0 / lc


def chd_edges(lays):
    return [
        [(k, i, j), hbound]
        for k in lays
        for i in range(nrow)
        for j in range(ncol)
        if i in (0, nrow - 1) or j in (0, ncol - 1)
    ]


def build_models(idx, test):
    name = cases[idx]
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
    if name == "mawpp_errors":
        return build_errors(sim, gwf)
    if name in skin_units:
        return build_skin(sim, gwf, name)

    if name == "mawpp_layer":
        k11, k22, k33 = 10.0, 10.0, 1.0
        scrn = (-10.0, -14.0)
        botm, lay = layer_botm, 1
    else:
        k11, k22, k33, *scrn = props[name]
        botm, lay = [bot], 0
    nlay = len(botm)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hbound)
    kfactor = [1.0] * nlay
    if name == "mawpp_layer":
        kfactor[0] = layer_k_ratio
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=0,
        k=[k11 * f for f in kfactor],
        k22=[k22 * f for f in kfactor],
        k33=[k33 * f for f in kfactor],
    )
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd_edges(range(nlay)))

    wellcell = (lay, iwell, iwell)
    condeqn = "CUMULATIVE" if name == "mawpp_cumul" else "THIEM"
    packagedata = [[0, radius, botm[-1], hbound, condeqn, 1]]
    connectiondata = [[0, 0, wellcell, scrn[0], scrn[1], hks, sradius]]
    if name == "mawpp_fcorr":
        perioddata = [[0, "status", "constant"], [0, "well_head", hfcorr]]
    else:
        perioddata = [[0, "rate", rate]]
    if name == "mawpp_full":
        # a partly screened MEAN well in another cell
        packagedata.append([1, radius, bot, hbound, "MEAN", 1])
        connectiondata.append([1, 0, (0, iwell, iwell - 2), -8.0, -12.0, hks, sradius])
        perioddata.append([1, "rate", rate / 10.0])
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        print_input=True,
        screen_geometry=True,
        flow_correction=name == "mawpp_fcorr",
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata={0: perioddata},
    )
    nwell = len(packagedata)
    obs = [(f"h{i + 1}", "head", i + 1) for i in range(nwell)]
    obs += [(f"q{i + 1}", "maw", i + 1, 1) for i in range(nwell)]
    maw.obs.initialize(continuous={(f"{name}.maw.obs.bin", "binary"): obs})
    cells = [wellcell] + [c[2] for c in connectiondata[1:]]
    gobs = [(f"hc{i + 1}", "head", c) for i, c in enumerate(cells)]
    flopy.mf6.ModflowUtlobs(gwf, continuous={(f"{name}.gwf.obs.bin", "binary"): gobs})
    return sim, None


def build_skin(sim, gwf, name):
    flopy.mf6.ModflowGwfdis(
        gwf,
        length_units=skin_units[name],
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delr,
        top=top,
        botm=[bot],
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hbound)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, k33=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd_edges([0]))
    packagedata, connectiondata, perioddata = [], [], []
    for ifno, (col, sbot, srad, _, _) in enumerate(skinwells):
        packagedata.append([ifno, radius, bot, hbound, "CUMULATIVE", 1])
        connectiondata.append([ifno, 0, (0, iwell, col), top, sbot, hks, srad])
        perioddata.append([ifno, "rate", rate / 10.0])
    flopy.mf6.ModflowGwfmaw(
        gwf,
        screen_geometry=True,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata={0: perioddata},
    )
    return sim, None


def build_errors(sim, gwf):
    nlay = 2
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delr,
        top=top,
        botm=layer_botm,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hbound)
    # the cell of the fifth well is convertible and that of the sixth uses
    # THICKSTRT
    icelltype = np.zeros((nlay, nrow, ncol), dtype=int)
    icelltype[1, 1, 5] = 1
    icelltype[1, 1, 6] = -1
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, thickstrt=True, k=10.0, k33=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd_edges([0, 1]))

    packagedata, connectiondata, perioddata = [], [], []
    for ifno, (condeqn, lay, stop, sbot) in enumerate(errwells):
        packagedata.append([ifno, radius, layer_botm[-1], hbound, condeqn, 1])
        k = hks_high if condeqn == "CUMULATIVE" else hks
        connectiondata.append([ifno, 0, (lay, 1, ifno + 1), stop, sbot, k, sradius])
        perioddata.append([ifno, "rate", rate])
    # a full screen in layer 1 that continues into a partial screen in layer 2
    ifno = len(errwells)
    packagedata.append([ifno, radius, layer_botm[-1], hbound, "THIEM", 2])
    connectiondata.append([ifno, 0, (0, 3, 3), top, layer_botm[0], hks, sradius])
    connectiondata.append([ifno, 1, (1, 3, 3), layer_botm[0], -14.0, hks, sradius])
    perioddata.append([ifno, "rate", rate])
    # a partial screen in layer 1 that continues into a full screen in layer 2
    ifno += 1
    packagedata.append([ifno, radius, layer_botm[-1], hbound, "THIEM", 2])
    connectiondata.append([ifno, 0, (0, 5, 5), -6.0, layer_botm[0], hks, sradius])
    connectiondata.append(
        [ifno, 1, (1, 5, 5), layer_botm[0], layer_botm[1], hks, sradius]
    )
    perioddata.append([ifno, "rate", rate])
    # a screen above the top of its cell
    ifno += 1
    packagedata.append([ifno, radius, layer_botm[-1], hbound, "THIEM", 1])
    connectiondata.append([ifno, 0, (1, 7, 7), -2.0, -6.0, hks, sradius])
    perioddata.append([ifno, "rate", rate])
    flopy.mf6.ModflowGwfmaw(
        gwf,
        screen_geometry=True,
        non_vertical_wells=True,
        packagedata=packagedata,
        connectiondata=connectiondata,
        angledata=[[3, 0, 10.0]],
        perioddata={0: perioddata},
    )
    return sim, None


def list_text(ws):
    with open(os.path.join(ws, "mfsim.lst")) as f:
        # messages are wrapped, so the line breaks are removed first
        return " ".join(f.read().split())


def connection_rows(ws, name):
    """Return the rows of the static well connection table, split into
    words."""
    with open(os.path.join(ws, f"{name}.lst")) as f:
        lines = f.read().splitlines()
    i = next(i for i, ln in enumerate(lines) if "STATIC WELL CONNECTION DATA" in ln)
    rules = [j for j in range(i + 1, len(lines)) if lines[j].strip().startswith("---")]
    return [lines[j].split() for j in range(rules[1] + 1, rules[2])]


def check_table(ws, name, k11, k22, k33, scrn_top, scrn_bot, c):
    """Check the pseudo-skin, its resistance, and the conductance in the
    connection table, which are written with three or four digits."""
    sp, rp = partial_penetration(k11, k22, k33, scrn_top, scrn_bot)
    # the last three columns, since there is no ANGLE column without
    # NON_VERTICAL_WELLS
    row = connection_rows(ws, name)[0]
    cond, sptab, rptab = (float(v) for v in row[-3:])
    # three digits round by up to 5e-3, plus a margin
    rtol = 6e-3
    assert np.isclose(sptab, sp, rtol=rtol), f"table pseudo-skin {sptab}, expected {sp}"
    assert np.isclose(rptab, rp, rtol=rtol), f"table resistance {rptab}, expected {rp}"
    assert np.isclose(cond, c, rtol=rtol), f"table conductance {cond}, expected {c}"


def check_output(idx, test):
    name = cases[idx]
    text = list_text(test.workspace)
    if name == "mawpp_errors":
        assert len(re.findall("partly screened connection of maw well", text)) == len(
            errmsgs
        )
        for ifno, icon, cause in errmsgs:
            pattern = (
                rf"partly screened connection of maw well {ifno} connection "
                rf"{icon} in cell \S+ {cause}"
            )
            assert re.search(pattern, text), f"missing error: well {ifno}, {cause}"
        assert "MAW well 9 screen bottom must be less than screen top" in text, (
            "missing error: screen outside its cell"
        )
        assert re.search(
            r"The skin hydraulic conductivity of maw well 3 connection 1 in "
            r"cell \S+ \(20\.0+\) is greater than the horizontal hydraulic "
            r"conductivity of the cell \(10\.0+\)",
            text,
        ), "missing error: skin K above the cell K"
        return

    skin = re.search(r"The skin of (\d+) partly screened connections", text)
    if name in skin_units:
        icol = 4 if name == "mawpp_skinf" else 3
        nexp = sum(1 for w in skinwells if w[icol])
        assert skin is not None and int(skin.group(1)) == nexp, (
            f"skin warning {skin and skin.group(0)}, expected {nexp} connections"
        )
        return
    assert skin is None, "unexpected skin warning"

    ws = test.workspace
    if name == "mawpp_layer":
        # the screened layer is 20 m thick, as in the other cases, so the
        # screen is shifted up 10 m to the elevations of the one-layer grid
        kprops = (10.0, 10.0, 1.0, -10.0 + 10.0, -14.0 + 10.0)
        c = thiem_conductance(*kprops)
    else:
        kprops = props[name]
        c = thiem_conductance(*kprops, cumulative=name == "mawpp_cumul")
    check_table(ws, name, *kprops, c)
    maw = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True).get_data()
    gwf = flopy.utils.Mf6Obs(ws / f"{name}.gwf.obs.bin", isBinary=True).get_data()
    hwell, q, hcell = maw["H1"][-1], maw["Q1"][-1], gwf["HC1"][-1]

    # flow from the cell to the well; with the flow correction the well head
    # is replaced by the screen bottom
    hlow = props[name][4] if name == "mawpp_fcorr" else hwell
    if name == "mawpp_fcorr":
        assert hwell < hlow, f"well head {hwell} is not below the screen bottom"
    qexp = c * (hcell - hlow)
    assert abs(qexp) > 1.0, f"flow is too small ({qexp})"
    assert np.isclose(q, qexp, rtol=1e-5), f"connection flow {q}, expected {qexp}"

    if name == "mawpp_full":
        # the MEAN well uses its own conductance over the screen
        ravg = 0.5 * (radius + sradius)
        cmean = hks * 2.0 * np.pi * ravg * 4.0 / (sradius - radius)
        qmean = cmean * (gwf["HC2"][-1] - maw["H2"][-1])
        assert np.isclose(maw["Q2"][-1], qmean, rtol=1e-6), (
            f"MEAN flow {maw['Q2'][-1]}, expected {qmean}"
        )
        # the MEAN connection has no pseudo-skin or resistance in the table,
        # so its row ends with the conductance
        row = connection_rows(ws, name)[1]
        assert np.isclose(float(row[-1]), cmean, rtol=6e-3), (
            f"MEAN row {row} does not end with the conductance {cmean}"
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
        xfail=name == "mawpp_errors",
    )
    test.run()
