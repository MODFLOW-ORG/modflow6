"""
Test the SCREEN_GEOMETRY option of the multi-aquifer well package against an
axisymmetric reference model.

The grid is a set of rings around the well (DISU), with exact conductances for
radial flow and constant heads at 2,000 m. The coarse model has one layer per
unit and the option. The reference splits each unit into thin layers and
connects the well to the screened layers only, with the rings starting at the
well radius and a SPECIFIED conductance of 2 pi K dz / ln(r0 / rw), where r0
is the radius of the inner node. A third model has one layer per unit without
the option. All three share the outer rings, so they differ only in the vertical
treatment.

The series averages the head over a uniform-flux screen, while the reference
has one head on the screen, so the option gives a little more drawdown. The
difference between the option and the reference changes by at most 0.7
percentage points on a grid with four times as many layers in a partly
screened aquifer, a ring growth of 1.04 instead of 1.15, and an inner face at
0.3 m instead of 0.5 m. Without the option the drawdown is 58 to 73 percent
low and the flow to a partly screened aquifer is 79 to 91 percent high.

Cases:
  - single-top    : 20 m aquifer, top 4 m screened, Kz = Kh; the option gives
                    1.5 percent more drawdown than the reference.
  - single-center : 20 m aquifer, center 4 m screened, Kz = Kh / 10; 0.7
                    percent more.
  - single-skin   : single-top with CUMULATIVE and a filter zone (K = Kh / 10
                    to 0.3 m), which the reference represents as a ring around
                    the screened layers; 1.4 percent more.
  - two-pump      : the well pumps two 20 m aquifers, the upper fully screened
                    and the top 4 m of the lower; confining unit K = Kh / 1,000.
                    The flow to the lower aquifer is 1.3 percent low.
  - two-idle      : the well does not pump; the lower aquifer has the higher
                    head, so water flows up the well; confining unit
                    K = Kh / 10,000. The flow is 1.1 percent low.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["single-top", "single-center", "single-skin", "two-pump", "two-idle"]

# rings: inner face radius, growth factor, and the outer radius
r_inner = 0.5
growth = 1.15
r_outer = 2000.0

# well radius and pumping rate
radius = 0.1
pump_rate = -500.0

# layers of the reference in a partly screened 20 m aquifer, a fully screened
# one, and the 4 m confining unit; flow is nearly horizontal in the last two
nsub_partial = 80
nsub_full = 20
nsub_confining = 4

kh = 10.0

# units (top, bottom, kh, kz, layers in the reference), the screen in each
# unit, and the boundary head of each unit
setups = {
    "single-top": (
        [(0.0, -20.0, kh, kh, nsub_partial)],
        [(0.0, -4.0)],
        [10.0],
        pump_rate,
    ),
    "single-center": (
        [(0.0, -20.0, kh, kh / 10.0, nsub_partial)],
        [(-8.0, -12.0)],
        [10.0],
        pump_rate,
    ),
    "single-skin": (
        [(0.0, -20.0, kh, kh, nsub_partial)],
        [(0.0, -4.0)],
        [10.0],
        pump_rate,
    ),
    "two-pump": (
        [
            (0.0, -20.0, kh, kh, nsub_full),
            (-20.0, -24.0, kh / 1.0e3, kh / 1.0e3, nsub_confining),
            (-24.0, -44.0, kh, kh, nsub_partial),
        ],
        [(0.0, -20.0), None, (-24.0, -28.0)],
        [10.0, 10.0, 10.0],
        pump_rate,
    ),
    "two-idle": (
        [
            (0.0, -20.0, kh, kh, nsub_full),
            (-20.0, -24.0, kh / 1.0e4, kh / 1.0e4, nsub_confining),
            (-24.0, -44.0, kh, kh, nsub_partial),
        ],
        [(0.0, -20.0), None, (-24.0, -28.0)],
        [10.0, 11.0, 12.0],
        0.0,
    ),
}

# filter zone (hydraulic conductivity, outer radius) of the CUMULATIVE case,
# which the reference represents as a ring around the screened layers; the
# inner face is moved out so that the effective radius is outside it
skins = {"single-skin": (1.0, 0.3)}
r_inner_skin = 1.0

# bounds of the checks: the drawdown with the option above the reference, as
# a fraction, and the largest drawdown without it; the flow to the lower
# aquifer with the option below the reference, as a fraction, and the
# smallest flow without it; and the well head difference (m)
drawdown_excess_max = 0.03
drawdown_plain_max = 0.7
flow_deficit_max = 0.02
flow_plain_min = 1.5
head_difference_max = 0.02

# index of the partly screened lower aquifer in the two-aquifer cases
ilower = 2

# models in each simulation: (name, reference, option)
models = [("fine", True, False), ("coarse", False, True), ("plain", False, False)]


def ring_faces(r_in):
    """Face radii of the rings, geometric from r_in to r_outer."""
    nintervals = int(np.ceil(np.log(r_outer / r_in) / np.log(growth)))
    faces = []
    for i in range(nintervals + 1):
        faces.append(r_in * (r_outer / r_in) ** (i / nintervals))
    return faces


def ring_geometry(faces, r_well):
    """
    Return the area and node radius of each ring. The inner cell is a disk at
    the MAW effective radius for DISU, sqrt(area / (8 pi)), or an annulus from
    r_well when r_well is given. The outer node is at the outer face.
    """
    nring = len(faces)
    area = []
    rnode = []
    for i in range(nring):
        if i > 0:
            area.append(np.pi * (faces[i] ** 2 - faces[i - 1] ** 2))
            rnode.append(np.sqrt(faces[i] * faces[i - 1]))
        elif r_well is None:
            area.append(np.pi * faces[0] ** 2)
            rnode.append(np.sqrt(area[0] / (8.0 * np.pi)))
        else:
            area.append(np.pi * (faces[0] ** 2 - r_well**2))
            rnode.append(np.sqrt(faces[0] * r_well))
    rnode[-1] = faces[-1]
    return area, rnode


def layering(units, fine):
    """Return the layer faces and the unit of each layer."""
    zfaces = [units[0][0]]
    unit_of_layer = []
    for iu in range(len(units)):
        top, bot, _, _, nsub = units[iu]
        nlay = nsub if fine else 1
        for j in range(1, nlay + 1):
            zfaces.append(top - (top - bot) * j / nlay)
            unit_of_layer.append(iu)
    return zfaces, unit_of_layer


def connections(screens, zfaces, unit_of_layer, fine):
    """
    Return (layer, unit, screen top, screen bottom) of each connection. The
    reference connects the layers inside a screen over their full thickness.
    """
    conns = []
    for lay in range(len(unit_of_layer)):
        iu = unit_of_layer[lay]
        if screens[iu] is None:
            continue
        scrn_top, scrn_bot = screens[iu]
        if not fine:
            conns.append((lay, iu, scrn_top, scrn_bot))
        elif zfaces[lay + 1] >= scrn_bot and zfaces[lay] <= scrn_top:
            conns.append((lay, iu, zfaces[lay], zfaces[lay + 1]))
    return conns


def binary(name, label, data):
    """Write an array as a binary external file, which is smaller than text."""
    return {"filename": f"{name}.{label}.bin", "binary": True, "data": data}


def disu_arrays(faces, area, rnode, zfaces):
    """DISU arrays; horizontal conductances are exact for radial flow."""
    nring = len(faces)
    nlay = len(zfaces) - 1
    top, bot, areas = [], [], []
    iac, ja, ihc, cl12, hwva = [], [], [], [], []
    for k in range(nlay):
        dz = zfaces[k] - zfaces[k + 1]
        for i in range(nring):
            n = k * nring + i
            top.append(zfaces[k])
            bot.append(zfaces[k + 1])
            areas.append(area[i])
            row = [(n, 1, 0.0, 0.0)]
            if k > 0:
                row.append((n - nring, 0, 0.5 * dz, area[i]))
            if i > 0:
                rf = faces[i - 1]
                row.append((n - 1, 1, rf * np.log(rnode[i] / rf), 2.0 * np.pi * rf))
            if i < nring - 1:
                rf = faces[i]
                row.append((n + 1, 1, rf * np.log(rf / rnode[i]), 2.0 * np.pi * rf))
            if k < nlay - 1:
                row.append((n + nring, 0, 0.5 * dz, area[i]))
            iac.append(len(row))
            for m, h, cl, w in row:
                ja.append(m)
                ihc.append(h)
                cl12.append(cl)
                hwva.append(w)
    return {
        "nodes": nlay * nring,
        "nja": len(ja),
        "top": top,
        "bot": bot,
        "area": areas,
        "iac": iac,
        "ja": ja,
        "ihc": ihc,
        "cl12": cl12,
        "hwva": hwva,
    }


def add_model(sim, name, case, fine, option):
    units, screens, heads, rate = setups[case]
    skin = skins.get(case)
    faces = ring_faces(r_inner if skin is None else r_inner_skin)
    if fine and skin is not None:
        faces = [skin[1]] + faces
    area, rnode = ring_geometry(faces, radius if fine else None)
    zfaces, unit_of_layer = layering(units, fine)
    nring = len(faces)
    nlay = len(zfaces) - 1
    conns = connections(screens, zfaces, unit_of_layer, fine)
    screened = [c[0] for c in conns]

    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    disu = disu_arrays(faces, area, rnode, zfaces)
    for label in ("top", "bot", "area", "iac", "ja", "ihc", "cl12", "hwva"):
        disu[label] = binary(name, label, disu[label])
    flopy.mf6.ModflowGwfdisu(gwf, nogrb=True, **disu)
    k, k33, strt = [], [], []
    for lay in range(nlay):
        _, _, kh_unit, kz_unit, _ = units[unit_of_layer[lay]]
        for i in range(nring):
            # the filter zone ring is isotropic
            if fine and skin is not None and i == 0 and lay in screened:
                k.append(skin[0])
                k33.append(skin[0])
            else:
                k.append(kh_unit)
                k33.append(kz_unit)
            strt.append(heads[unit_of_layer[lay]])
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=0, k=binary(name, "k", k), k33=binary(name, "k33", k33)
    )
    flopy.mf6.ModflowGwfic(gwf, strt=binary(name, "strt", strt))
    chd = []
    for lay in range(nlay):
        chd.append([(lay * nring + nring - 1,), heads[unit_of_layer[lay]]])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    # the reference uses the radial conductance from the well to the inner
    # node; the coarse models use CUMULATIVE for the case with a filter zone
    connectiondata = []
    for icon in range(len(conns)):
        lay, iu, scrn_top, scrn_bot = conns[icon]
        hk_skin, sradius = 0.0, 0.0
        if fine:
            kwell = units[iu][2] if skin is None else skin[0]
            dz = scrn_top - scrn_bot
            hk_skin = 2.0 * np.pi * kwell * dz / np.log(rnode[0] / radius)
        elif skin is not None:
            hk_skin, sradius = skin
        connectiondata.append(
            [0, icon, (lay * nring,), scrn_top, scrn_bot, hk_skin, sradius]
        )
    if fine:
        condeqn = "specified"
    elif skin is None:
        condeqn = "thiem"
    else:
        condeqn = "cumulative"
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        screen_geometry=option,
        packagedata=[[0, radius, zfaces[-1], heads[0], condeqn, len(conns)]],
        connectiondata=connectiondata,
        perioddata={0: [[0, "rate", rate]]},
    )
    obs = [("head", "head", 1)]
    for icon in range(len(conns)):
        obs.append((f"q{icon + 1}", "maw", 1, icon + 1))
    maw.obs.initialize(continuous={(f"{name}.maw.obs.bin", "binary"): obs})


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(
        sim,
        outer_maximum=50,
        outer_dvclose=1e-7,
        inner_maximum=2000,
        inner_dvclose=1e-8,
        rcloserecord=[1e-6, "strict"],
        linear_acceleration="BICGSTAB",
        preconditioner_levels=7,
        preconditioner_drop_tolerance=1e-4,
    )
    for model, fine, option in models:
        add_model(sim, model, name, fine, option)
    return sim, None


def well_results(ws, name, setup, fine):
    """Return the well head and the flow from the well to each unit."""
    units, screens, _, _ = setup
    zfaces, unit_of_layer = layering(units, fine)
    conns = connections(screens, zfaces, unit_of_layer, fine)
    obs = flopy.utils.Mf6Obs(ws / f"{name}.maw.obs.bin", isBinary=True)
    data = obs.get_data()
    flows = np.zeros(len(units))
    for icon in range(len(conns)):
        flows[conns[icon][1]] += data[f"Q{icon + 1}"][-1]
    return data["HEAD"][-1], flows


def check_output(idx, test):
    name = cases[idx]
    setup = setups[name]
    ws = test.workspace
    hf, qf = well_results(ws, "fine", setup, True)
    hc, qc = well_results(ws, "coarse", setup, False)
    hp, qp = well_results(ws, "plain", setup, False)
    h0 = setup[2][0]

    if name.startswith("single"):
        # the option gives a little more drawdown than the reference, and
        # one layer without the option gives much less
        sf, sc, sp = h0 - hf, h0 - hc, h0 - hp
        ratio = (sc - sf) / sf
        assert 0.0 < ratio < drawdown_excess_max, (
            f"drawdown: reference {sf}, option {sc}"
        )
        assert sp < drawdown_plain_max * sf, f"drawdown: reference {sf}, no option {sp}"
    else:
        # the flow to the partly screened lower aquifer is a little low with
        # the option, and much too high without it
        error = (qc[ilower] - qf[ilower]) / abs(qf[ilower])
        assert -flow_deficit_max < error < 0.0, (
            f"lower aquifer flow: reference {qf[ilower]}, option {qc[ilower]}"
        )
        assert abs(qp[ilower]) > flow_plain_min * abs(qf[ilower]), (
            f"lower aquifer flow: reference {qf[ilower]}, no option {qp[ilower]}"
        )
        assert abs(hc - hf) < head_difference_max, (
            f"well head: reference {hf}, option {hc}"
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
    )
    test.run()
