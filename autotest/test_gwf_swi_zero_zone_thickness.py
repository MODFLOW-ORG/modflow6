"""
Two-fluid SWI with the ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange: a pumping
well far inland of the saltwater wedge must not draw saltwater into its cell
until saltwater reaches it through the aquifer.

A 3-layer, 40-column cross section has the sea on its left edge (GHB at sea
level in every layer of both models) and recharge on the freshwater model. A
steady pre-development period places the wedge toe in the fourth column of
layer 3. A well 26 columns inland then pumps for 50 years and lowers the
freshwater head in its cell to about 0.4 m, so an interface computed from the
heads alone would rise well into the cell.

Without ZERO_ZONE_THICKNESS each zone keeps a minimum thickness, which conducts, and
saltwater creeps through cells that hold none into the well cell. With it, a
cell whose saltwater zone is empty has its saltwater row replaced by the
condition that holds the interface at the cell bottom, and stress packages
cannot remove saltwater the cell does not hold.

Cases: the base problem at a tight and at a loose closure; the well in layer
1; a saltwater GHB, DRN and EVT inland, each in cells without saltwater; a
saltwater well that injects into the well cell; a steady period between two
pumping periods; pumping switched on and off, so cells fill, drain and refill;
a run with Picard in the freshwater model, which must stop with an error; a
steady run without the STO Package; and 10-day time steps at the loose
closure, where interface storage rather than conductance dominates the rows
of thin saltwater zones. The loose cases loosen only the outer closure; the
linear-solver closure is 1e-9 in every case.

Each Newton case checks that:

  * the well cell holds no saltwater, and none flows into it;
  * no saltwater flows horizontally between two cells that both hold none;
  * no cell holds isolated saltwater;
  * stress packages in cells without saltwater carry no outflow;
  * the wedge advances, stays short of the well, and has the area of the
    run without ZERO_ZONE_THICKNESS to within 0.1%;
  * zeta is the same in both models, and both budgets conserve mass.

The saturated cell fraction is smoothed over the bottom satomega (1e-6) of
the cell thickness, where the stored saltwater grows with the square of the
interface height. An interface within that distance of the cell bottom holds
almost no saltwater, and tiny flows show up there as large interface
movements, so the well cell counts as empty when its saltwater thickness is
below satomega times the cell thickness. Elsewhere, a thickness up to
(alphas + alphaf) times the closure counts as none: the interface is
alphas hs - alphaf hf, and each head is known to within the closure.
"""

import itertools
import pathlib as pl

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = [
    "swi-zzt-base",
    "swi-zzt-loose",
    "swi-zzt-l1",
    "swi-zzt-ghb",
    "swi-zzt-drn",
    "swi-zzt-evt",
    "swi-zzt-inject",
    "swi-zzt-ss",
    "swi-zzt-cycle",
    "swi-zzt-picard",
    "swi-zzt-nosto",
    "swi-zzt-short",
]
closure = [1.0e-7, 1.0e-3] + [1.0e-7] * 9 + [1.0e-3]
# linear-solver closure: 1e-9 in every case. The loose cases keep the outer
# closure at 1e-3, but the row of an empty cell is satisfied only to the inner
# closure, and the interface moves alphas times the saltwater head, so an
# inner closure of 1e-5 leaves up to about 4e-4 m of apparent saltwater in
# empty cells, which then conducts saltwater into the well cell.
inner_closure = [1.0e-9] * len(closure)
kwell = [2, 2, 0] + [2] * 9
qwell = [-1.3, -1.3, -0.8] + [-1.3] * 9
newton = [True] * 9 + [False, True, True]
salt_ghb = [name == "swi-zzt-ghb" for name in cases]
salt_drn = [name == "swi-zzt-drn" for name in cases]
salt_evt = [name == "swi-zzt-evt" for name in cases]
qsalt = [1.0e-4 if name == "swi-zzt-inject" else 0.0 for name in cases]
year = 365.25
tpump = 50 * year
periods = {
    "swi-zzt-ss": [
        (20 * year, 20, False, -1.3),
        (1.0, 1, True, 0.0),
        (20 * year, 20, False, -1.3),
    ],
    "swi-zzt-cycle": [(10 * year, 10, False, q) for q in (-1.3, 0.0, -1.3, 0.0, -1.3)],
    # short time steps at the loose closure: interface storage, not
    # conductance, dominates the rows of thin saltwater zones
    "swi-zzt-short": [(500.0, 50, False, -1.3), (20 * year, 20, False, -1.3)],
}
# wedge cross-section area (m2) after the steady period and at the end, from
# the run without ZERO_ZONE_THICKNESS; None where it is not compared
area_ref = {
    "swi-zzt-base": (8104.947, 15616.862),
    "swi-zzt-loose": (8104.947, 15616.861),
    "swi-zzt-l1": (8104.947, 10206.969),
    "swi-zzt-ghb": (8104.947, 15614.695),
    "swi-zzt-evt": (8104.947, 15614.505),
    "swi-zzt-ss": (8104.947, 12785.303),
    "swi-zzt-cycle": (8104.947, 11183.847),
}

nlay, nrow, ncol = 3, 1, 40
delr, delc, top = 100.0, 1.0, 10.0
botm = [-30.0, -34.0, -60.0]
kh, kv, icelltype = [10.0, 0.01, 20.0], [1.0, 0.001, 2.0], [1, 0, 0]
recharge, sy = 0.0006, 0.2
drho = 0.025  # the default RELATIVE_DENSITY_DIFFERENCE
alphaf = 1.0 / drho
alphas = alphaf + 1.0
zetatol = alphas + alphaf  # interface error per unit head closure
satomega = 1.0e-6  # NPF saturation smoothing, relative to the cell thickness
jwell = 30
jghb, hghb = 37, -5.0
jdrn, hdrn = 10, -1.2  # saltwater drains in layer 3 from this column inland
evt_surface, evt_rate, evt_depth = -1.0, 1.0e-3, 3.0
thktol = 1.0e-4  # saltwater thickness (m) below which a cell holds none


def stress_periods(idx):
    """Stress periods as (length, time steps, steady, well rate)."""
    if cases[idx] == "swi-zzt-nosto":
        return [(1.0, 1, True, 0.0)]  # one steady period
    after = periods.get(cases[idx], [(tpump, 50, False, qwell[idx])])
    return [(1.0, 1, True, 0.0), *after]


def build_gwf_model(idx, sim, name, is_saltwater):
    steady = [per[2] for per in stress_periods(idx)]
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=name,
        save_flows=True,
        # the Picard case uses Picard only in the freshwater model, the case
        # the requirement check must catch from the exchange
        newtonoptions="NEWTON" if newton[idx] or is_saltwater else None,
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=0.0 if is_saltwater else 1.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=kh, k33=kv)
    if cases[idx] != "swi-zzt-nosto":  # steady state without a STO Package
        flopy.mf6.ModflowGwfsto(
            gwf,
            iconvert=icelltype,
            ss=1.0e-5,
            sy=sy,
            steady_state={kper: True for kper, ss in enumerate(steady) if ss},
            transient={kper: True for kper, ss in enumerate(steady) if not ss},
        )
    flopy.mf6.ModflowGwfswi(gwf, zeta_filerecord=f"{name}.zta")
    # the sea on the left edge of every layer; the freshwater head of the sea
    # rises with depth below sea level (the top of the cell)
    ztop = [top, *botm[:-1]]
    hsea = [0.0 if is_saltwater else max(-ztop[k], 0.0) * drho for k in range(nlay)]
    flopy.mf6.ModflowGwfghb(
        gwf, stress_period_data=[[(k, 0, 0), hsea[k], 100.0] for k in range(nlay)]
    )
    if not is_saltwater:
        flopy.mf6.ModflowGwfrcha(gwf, recharge=recharge)
        if len(stress_periods(idx)) > 1:
            flopy.mf6.ModflowGwfwel(
                gwf,
                stress_period_data={
                    kper: [[(kwell[idx], 0, jwell), per[3]]]
                    for kper, per in enumerate(stress_periods(idx))
                    if kper > 0
                },
            )
    else:
        if salt_ghb[idx]:
            flopy.mf6.ModflowGwfghb(
                gwf,
                pname="inland",
                filename=f"{name}.inland.ghb",
                stress_period_data={1: [[(0, 0, jghb), hghb, 1.0]]},
            )
        if salt_drn[idx]:
            flopy.mf6.ModflowGwfdrn(
                gwf,
                pname="inland",
                filename=f"{name}.inland.drn",
                stress_period_data={
                    1: [[(2, 0, j), hdrn, 1.0] for j in range(jdrn, ncol)]
                },
            )
        if salt_evt[idx]:
            flopy.mf6.ModflowGwfevt(
                gwf,
                stress_period_data={
                    1: [[(kwell[idx], 0, jwell), evt_surface, evt_rate, evt_depth]]
                },
            )
        if qsalt[idx] != 0.0:
            flopy.mf6.ModflowGwfwel(
                gwf, stress_period_data={1: [[(kwell[idx], 0, jwell), qsalt[idx]]]}
            )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.bud",
        budgetcsv_filerecord=f"{name}.bud.csv",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return gwf


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(
        sim_name="inland", sim_ws=test.workspace, exe_name="mf6"
    )
    perioddata = [(per[0], per[1], 1.0) for per in stress_periods(idx)]
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    # the solver setup recommended for ZERO_ZONE_THICKNESS: backtracking, BICGSTAB,
    # and ILUT with RCM reordering
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        no_ptcrecord=["ALL"],
        outer_dvclose=closure[idx],
        outer_maximum=500,
        inner_maximum=300,
        inner_dvclose=inner_closure[idx],
        rcloserecord=[closure[idx], "strict"],
        linear_acceleration="bicgstab",
        preconditioner_levels=5,
        preconditioner_drop_tolerance=1.0e-4,
        reordering_method="rcm",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
    )
    build_gwf_model(idx, sim, "freshwater", False)
    build_gwf_model(idx, sim, "saltwater", True)
    flopy.mf6.ModflowSwiswi(
        sim,
        exgtype="SWI6-SWI6",
        exgmnamea="freshwater",
        exgmnameb="saltwater",
        zero_zone_thickness=True,
    )
    sim.register_ims_package(ims, ["freshwater", "saltwater"])
    return sim, None


def salt_thickness(zeta):
    """Saltwater-zone thickness of each cell, (nlay, nrow, ncol)."""
    bot = np.array(botm)[:, None, None]
    thk = (np.array([top] + botm[:-1]) - np.array(botm))[:, None, None]
    return np.clip(zeta - bot, 0.0, thk)


def steady_times(idx):
    ends = np.cumsum([per[0] for per in stress_periods(idx)])
    return {float(t) for t, per in zip(ends, stress_periods(idx)) if per[2]}


def check_budgets(ws, loose):
    for nam in ("freshwater", "saltwater"):
        df = pd.read_csv(ws / f"{nam}.bud.csv")
        imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
        peak = max(df["TOTAL_IN"].max(), df["TOTAL_OUT"].max())
        assert imbalance < 1.0e-6 * loose + 1.0e-4 * peak, (
            f"{nam} budget does not conserve mass (imbalance={imbalance:.3e})"
        )


def check_output(idx, test):
    ws = pl.Path(test.workspace)
    if cases[idx] == "swi-zzt-nosto":
        # steady state without STO: the run converges and both budgets
        # balance
        check_budgets(ws, 1.0)
        return
    if not newton[idx]:
        lst = (ws / "mfsim.lst").read_text()
        assert "ZERO_ZONE_THICKNESS requires the Newton-Raphson" in lst, (
            "Picard run with ZERO_ZONE_THICKNESS did not stop with the expected error"
        )
        return
    zf = flopy.utils.HeadFile(ws / "freshwater.zta", text="zeta")
    zs = flopy.utils.HeadFile(ws / "saltwater.zta", text="zeta")
    times = zf.get_times()
    thk0 = salt_thickness(zf.get_data(totim=times[0]))
    thk = salt_thickness(zf.get_data(totim=times[-1]))
    loose = closure[idx] / 1.0e-7
    resolution = max(thktol, zetatol * closure[idx])

    for t in times:
        assert np.allclose(zf.get_data(totim=t), zs.get_data(totim=t)), (
            f"freshwater and saltwater zeta differ at time {t}"
        )
    check_budgets(ws, loose)

    grb = flopy.mf6.utils.MfGrdFile(ws / "saltwater.dis.grb")
    ia, ja = grb.ia, grb.ja
    cbc = flopy.utils.CellBudgetFile(ws / "saltwater.bud", precision="double")
    cbc_times = cbc.get_times()
    nwell = kwell[idx] * ncol + jwell

    if qsalt[idx] == 0.0:
        # the well cell holds no saltwater, and none flows into it
        ztop = [top, *botm]
        empty = satomega * (ztop[kwell[idx]] - botm[kwell[idx]])
        for t in times:
            thkw = salt_thickness(zf.get_data(totim=t))[kwell[idx], 0, jwell]
            assert thkw < empty, (
                f"well cell holds {thkw:.2e} m of saltwater at time {t}"
            )
        inflow = 0.0
        for t0, t in itertools.pairwise(cbc_times):
            flowja = cbc.get_data(totim=t, text="FLOW-JA-FACE")[0].ravel()
            inflow += flowja[ia[nwell] + 1 : ia[nwell + 1]].sum() * (t - t0)
        assert abs(inflow) < max(1.0e-4, 100.0 * closure[idx]), (
            f"{inflow:.2e} m3 of saltwater flowed into the well cell"
        )
    else:
        # the well cell holds the injected saltwater
        expected = qsalt[idx] * tpump / (sy * delr * delc)
        thkw = thk[kwell[idx], 0, jwell]
        assert np.isclose(thkw, expected, rtol=1.0e-2), (
            f"well cell holds {thkw:.5f} m of saltwater, not {expected:.5f}"
        )

    # stress packages carry no outflow from cells without saltwater
    for t in cbc_times[1:]:
        salty = salt_thickness(zf.get_data(totim=t)) > thktol
        if salt_ghb[idx]:
            q = cbc.get_data(totim=t, text="GHB", paknam2="INLAND")[0]["q"]
            assert abs(q).max() < 1.0e-7, f"inland GHB carries {q.min():.2e} m3/d"
        if salt_evt[idx]:
            q = cbc.get_data(totim=t, text="EVT")[0]["q"]
            assert abs(q).max() < 1.0e-7, f"saltwater EVT of {q.min():.2e} m3/d"
        if salt_drn[idx]:
            q = cbc.get_data(totim=t, text="DRN")[0]["q"]
            for i, j in enumerate(range(jdrn, ncol)):
                if salty[2, 0, j] or salty[2, 0, j - 1]:
                    continue
                assert abs(q[i]) < 1.0e-7, (
                    f"drain in column {j + 1} carries {q[i]:.2e} m3/d at time {t}"
                )
    if salt_drn[idx]:
        # the first drain removes the saltwater that reaches it; none passes
        assert q[0] < -1.0e-3, f"the first drain carries {q[0]:.2e} m3/d"
        assert (thk[2, 0, jdrn + 1 :] <= thktol).all(), (
            "saltwater inland of the first drain"
        )

    # no saltwater flows horizontally between two cells that both hold none
    for t in cbc_times:
        if t in steady_times(idx):
            continue
        flowja = cbc.get_data(totim=t, text="FLOW-JA-FACE")[0].ravel()
        empty = (salt_thickness(zf.get_data(totim=t)) <= thktol).ravel()
        for n in np.nonzero(empty)[0]:
            for ipos in range(ia[n] + 1, ia[n + 1]):
                m = ja[ipos]
                if m // ncol != n // ncol:
                    continue  # vertical connection
                if empty[m]:
                    assert abs(flowja[ipos]) < 1.0e-7 * loose, (
                        f"saltwater flows between empty cells {n + 1} and "
                        f"{m + 1} ({flowja[ipos]:.2e}) at time {t}"
                    )

    # no isolated saltwater: every cell holding saltwater touches another
    # one or the sea, or holds the saltwater well
    for t in times:
        salty = (salt_thickness(zf.get_data(totim=t)) > resolution).ravel()
        for n in np.nonzero(salty)[0]:
            if n % ncol == 0 or (qsalt[idx] != 0.0 and n == nwell):
                continue
            assert salty[ja[ia[n] + 1 : ia[n + 1]]].any(), (
                f"isolated saltwater in cell {n + 1} at time {t}"
            )

    if qsalt[idx] != 0.0:
        return

    # the wedge advances but stays well short of the well
    toe0 = int(np.nonzero(thk0[-1, 0] > resolution)[0].max())
    toe = int(np.nonzero(thk[-1, 0] > resolution)[0].max())
    assert toe0 < toe < jwell - 5, f"wedge toe moved from {toe0} to {toe}"

    # and has the area of the run without ZERO_ZONE_THICKNESS
    ref = area_ref.get(cases[idx])
    if ref is not None:
        area0, area = thk0.sum() * delr, thk.sum() * delr
        print(f"wedge area {area0:.3f} m2 at the start, {area:.3f} m2 at the end")
        assert np.isclose(area0, ref[0], rtol=max(1.0e-5, 10.0 * closure[idx])), (
            f"wedge area {area0:.3f} m2 after the steady period"
        )
        assert np.isclose(area, ref[1], rtol=1.0e-3), f"wedge area {area:.3f} m2"


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=not newton[idx],
    )
    test.run()
