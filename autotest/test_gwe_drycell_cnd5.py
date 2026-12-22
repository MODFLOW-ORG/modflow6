"""
Conduction-only heat transport in partly saturated and dry cells.

Uses the cross section of test_gwe_gwegwe_drycell.py as single models, without
a model split or exchange. A two-layer cross section has an upper layer that is
partly saturated in the first stress period. Lowering the head at the right
boundary in the second stress period dries the upper layer in columns 7 to 12.

Cross section of the model (not to scale), with each column 10 m wide:

               1   2   3   4   5   6   7   8   9  10  11  12    column
    z = 10   +---+---+---+---+---+---+---+---+---+---+---+---+
             | C | p | p | p | p | p | d | d | d | d | d | d |  layer 1, start 10 C
    z = 5    +---+---+---+---+---+---+---+---+---+---+---+---+
             | C |   |   |   |   |   |   |   |   |   |   | H |  layer 2, start 20 C
    z = 0    +---+---+---+---+---+---+---+---+---+---+---+---+

   C: CHD with head 8 m and CTP with temperature 20 C
   H: CHD with head 7.5 m in stress period 1 and 1.0 m in stress period 2
   p: cell that is partly saturated in stress period 1
   d: cell that is partly saturated in stress period 1 and dry in stress
      period 2

Two energy models, gwe_xt3d and gwe_tpf, are driven by the one flow model gwf.
All dispersivities are zero, so CND represents conduction only, and the
conduction tensor is isotropic. The models differ only in using XT3D or the
two-point formulation (XT3D_OFF) in CND.

Heat is conducted through the full thickness of a cell, through the water of
its saturated part and the solids of all of it. The checks for both models are:
  - the upper layer is partly saturated in stress period 1 and dries in
    stress period 2 as designed,
  - dry cells stay active and their temperature changes after they go dry,
  - heat is conducted horizontally through dry cells,
  - between two dry cells, where no water flows, the flow-ja-face follows
    Fourier's law with the full cell thickness and the bulk thermal
    conductivity of the solids, (1 - porosity) * kts,
  - the budget of every cell balances in both stress periods, so
    flow-ja-face reports the heat flows of the solved equations,
  - XT3D and the two-point formulation give the same temperatures.

Cases:
  - cnd5    : standard formulation in the flow model.
  - cnd5_nr : Newton-Raphson formulation in the flow model.
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["cnd5", "cnd5_nr"]
newton = [False, True]

nlay, nrow, ncol = 2, 1, 12
delr, delc = 10.0, 10.0
top, botm = 10.0, [5.0, 0.0]
hk, ss, sy = 5.0, 1.0e-5, 0.1
strt = 8.0
hleft = 8.0
hright = [7.5, 1.0]
nper = 2
perioddata = [(100.0, 10, 1.0), (100.0, 20, 1.0)]
porosity = 0.3

# energy properties, time in days
cpw, rhow = 4183.0, 1000.0
cps, rhos = 760.0, 1500.0
ktw = 0.5918 * 86400.0
kts = 2.0 * 86400.0
temp_upper, temp_lower = 10.0, 20.0
temp_left = 20.0

# energy models and whether each uses XT3D_OFF
gwe_models = {"gwe_xt3d": False, "gwe_tpf": True}

# largest allowed per-cell budget residual, relative to the sum of the
# absolute budget terms of the cell
budget_rtol = 1e-6

# largest allowed temperature difference between gwe_xt3d and gwe_tpf;
# isotropic conduction on a rectangular grid needs no cross terms, so both
# formulations should agree to well within the solver closure
xt3d_atol = 1e-5

# largest allowed relative difference between the flow-ja-face of two dry
# cells and Fourier's law
fourier_rtol = 1e-6


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)

    # flow model
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname="gwf",
        save_flows=True,
        newtonoptions="NEWTON UNDER_RELAXATION" if newton[idx] else None,
    )
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=hk, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=ss, sy=sy, transient={0: True})
    # both layers on the left; the lower layer only on the right, so the
    # falling head there can drain the upper layer
    chd = {
        kper: [((k, 0, 0), hleft) for k in range(nlay)]
        + [((nlay - 1, 0, ncol - 1), hright[kper])]
        for kper in range(nper)
    }
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    add_ims(sim, "flow", ["gwf"])

    # energy models, conduction only
    ctp = {0: [((k, 0, 0), temp_left) for k in range(nlay)]}
    for gwename, use_xt3d_off in gwe_models.items():
        gwe = flopy.mf6.ModflowGwe(sim, modelname=gwename, save_flows=True)
        flopy.mf6.ModflowGwedis(
            gwe,
            nlay=nlay,
            nrow=nrow,
            ncol=ncol,
            delr=delr,
            delc=delc,
            top=top,
            botm=botm,
        )
        flopy.mf6.ModflowGweic(gwe, strt=[temp_upper, temp_lower])
        flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
        flopy.mf6.ModflowGwecnd(
            gwe,
            xt3d_off=use_xt3d_off,
            alh=0.0,
            alv=0.0,
            ath1=0.0,
            ath2=0.0,
            atv=0.0,
            ktw=ktw,
            kts=kts,
        )
        flopy.mf6.ModflowGweest(
            gwe,
            porosity=porosity,
            heat_capacity_water=cpw,
            density_water=rhow,
            heat_capacity_solid=cps,
            density_solid=rhos,
        )
        flopy.mf6.ModflowGwessm(gwe)
        flopy.mf6.ModflowGwectp(gwe, stress_period_data=ctp)
        flopy.mf6.ModflowGweoc(
            gwe,
            temperature_filerecord=f"{gwename}.ucn",
            budget_filerecord=f"{gwename}.cbc",
            saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "ALL")],
        )
        flopy.mf6.ModflowGwfgwe(
            sim,
            exgtype="GWF6-GWE6",
            exgmnamea="gwf",
            exgmnameb=gwename,
            filename=f"{gwename}.gwfgwe",
        )
        add_ims(sim, gwename, [gwename])
    return sim, None


def add_ims(sim, name, models):
    ims = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        outer_maximum=200,
        inner_maximum=300,
        inner_dvclose=1e-10,
        rcloserecord=1e-8,
        linear_acceleration="bicgstab",
        filename=f"{name}.ims",
    )
    sim.register_ims_package(ims, models)


def load(ws, name, text):
    ext = "hds" if text == "HEAD" else "ucn"
    obj = flopy.utils.HeadFile(os.path.join(ws, f"{name}.{ext}"), text=text)
    return obj.get_alldata()


def model_flowja(cbc):
    """Flow-ja-face arrays of the model, one per time step."""
    return [
        d.flatten()
        for d in cbc.get_data(text="FLOW-JA-FACE")
        if not isinstance(d, np.recarray)
    ]


def budget_residuals(cbc, ia):
    """
    Relative budget residual of each cell in each time step, shape
    (ntimes, nodes). The residual of a cell is the sum of its storage,
    flow-ja-face and boundary terms, divided by the sum of their absolute
    values.
    """
    nodes = len(ia) - 1
    result = []
    for kstpkper in cbc.get_kstpkper():
        net = np.zeros(nodes)
        gross = np.zeros(nodes)
        for d in cbc.get_data(kstpkper=kstpkper):
            if isinstance(d, np.recarray):
                np.add.at(net, d["node"] - 1, d["q"])
                np.add.at(gross, d["node"] - 1, np.abs(d["q"]))
                continue
            d = d.flatten()
            if d.size == nodes:
                net += d
                gross += np.abs(d)
            else:  # flow-ja-face, summed over the connections of each cell
                for n in range(nodes):
                    q = d[ia[n] + 1 : ia[n + 1]]
                    net[n] += q.sum()
                    gross[n] += np.abs(q).sum()
        result.append(np.abs(net) / np.where(gross > 0.0, gross, 1.0))
    return np.array(result)


def check_output(idx, test):
    ws = test.workspace
    grb = flopy.mf6.utils.MfGrdFile(os.path.join(ws, "gwf.dis.grb"))
    ia, ja = grb.ia, grb.ja
    nsteps = [p[1] for p in perioddata]
    iper = np.repeat(np.arange(nper), nsteps)  # stress period of each step

    # the upper layer must be partly saturated in stress period 1 and the
    # cells that dry in stress period 2 must be dry at its end
    head = load(ws, "gwf", "HEAD")
    hup = head[:, 0, 0, :]  # (ntimes, ncol)
    partsat = (hup > botm[0]) & (hup < top)
    upper_dry = hup < botm[0]
    assert partsat[iper == 0][:, 1:].all(), (
        "upper layer is not partly saturated in all of stress period 1: "
        f"{hup[iper == 0][-1]}"
    )
    dry_cols = np.nonzero(upper_dry[-1])[0]
    assert dry_cols.size >= 2, f"fewer than two upper-layer cells went dry: {hup[-1]}"
    assert not upper_dry[iper == 0].any(), "upper-layer cells dry in stress period 1"

    failures = []
    temps = {}
    for gwename in gwe_models:
        temp = load(ws, gwename, "TEMPERATURE")
        temps[gwename] = temp
        tup = temp[:, 0, 0, :]
        cbc = flopy.utils.CellBudgetFile(os.path.join(ws, f"{gwename}.cbc"))
        flowja = model_flowja(cbc)

        # dry cells must stay active in GWE, and their temperature must keep
        # changing through conduction
        if not np.all(tup[-1, dry_cols] > -1e29):
            failures.append(f"{gwename}: dry cells were made inactive: {tup[-1]}")
        for j in dry_cols:
            first = np.argmax(upper_dry[:, j])
            if abs(tup[-1, j] - tup[first, j]) <= 1e-3:
                failures.append(
                    f"{gwename}: temperature of dry cell (1, 1, {j + 1}) did not "
                    f"change after it went dry ({tup[first, j]} -> {tup[-1, j]})"
                )

        # heat must be conducted horizontally through dry cells, and between
        # two dry cells it must follow Fourier's law with the full thickness
        # and the bulk conductivity of the solids
        q = flowja[-1]
        ktbulk = (1.0 - porosity) * kts
        cond = ktbulk * delc * (top - botm[0]) / delr
        for j in dry_cols:
            n = j  # upper layer, row 0: node index equals column index
            qhor = [
                abs(q[ipos]) for ipos in range(ia[n] + 1, ia[n + 1]) if ja[ipos] < ncol
            ]
            if max(qhor) <= 0.0:
                failures.append(
                    f"{gwename}: no horizontal flow-ja-face for dry cell "
                    f"(1, 1, {j + 1})"
                )
            for ipos in range(ia[n] + 1, ia[n + 1]):
                m = ja[ipos]
                if m >= ncol or m not in dry_cols:
                    continue
                expected = cond * (tup[-1, m] - tup[-1, n])
                if abs(q[ipos] - expected) > fourier_rtol * abs(expected):
                    failures.append(
                        f"{gwename}: flow-ja-face from dry cell (1, 1, {m + 1}) "
                        f"into dry cell (1, 1, {j + 1}) is {q[ipos]:.6e}, "
                        f"Fourier's law gives {expected:.6e}"
                    )

        # the budget of every cell must balance in both stress periods
        rel = budget_residuals(cbc, ia)
        for kper in range(nper):
            worst = rel[iper == kper].max(axis=0)
            bad = np.nonzero(worst > budget_rtol)[0]
            if bad.size:
                cells = ", ".join(f"node {n + 1}: {worst[n]:.1e}" for n in bad)
                failures.append(
                    f"{gwename}: relative cell budget residual above "
                    f"{budget_rtol} in stress period {kper + 1} ({cells})"
                )

    # XT3D and the two-point formulation must give the same temperatures
    diff = np.abs(temps["gwe_xt3d"] - temps["gwe_tpf"])
    if diff.max() > xt3d_atol:
        i = np.unravel_index(np.argmax(diff), diff.shape)
        failures.append(
            f"temperatures with XT3D and XT3D_OFF differ by up to "
            f"{diff.max():.2e} (time step {i[0] + 1}, cell "
            f"({i[1] + 1}, {i[2] + 1}, {i[3] + 1})), above {xt3d_atol}"
        )

    assert not failures, "\n".join(failures)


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
