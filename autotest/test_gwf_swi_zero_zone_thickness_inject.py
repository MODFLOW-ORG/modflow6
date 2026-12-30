"""
Two-fluid SWI with the ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange:
saltwater injected into a confined aquifer that holds only freshwater.

The aquifer is a one-layer cross section, 2 km long and 30 m thick, with
freshwater boundaries at both ends that keep it full of freshwater. The
saltwater model has no boundary. A well in the center column injects
saltwater for a year, and the saltwater is then stored for a year. The
injection cell starts with no saltwater: the interface is exactly at the
cell bottom, so the cell has no saltwater conductance and no saltwater
storage derivative, and its row of the saltwater model has a zero diagonal.

Cases:

  * transient: every cubic meter injected stays in the aquifer as saltwater,
    and both budgets balance;
  * steady: the same well in a steady period; the saltwater has no outlet,
    so the problem has no solution and the run must not converge.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["swi-zzt-inj-tr", "swi-zzt-inj-ss"]
steady = [False, True]

ncol, delr, top, bot = 200, 10.0, -30.0, -60.0
k, sy, ss, drho = 10.0, 0.2, 1.0e-5, 0.025
alphaf, alphas = 1.0 / drho, 1.0 / drho + 1.0
hf0 = 1.0
hs0 = (bot + alphaf * hf0) / alphas  # interface at the aquifer bottom
jwell, qwell = ncol // 2, 0.05
year, nstp = 365.25, 12


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(sim_ws=test.workspace, exe_name="mf6")
    if steady[idx]:
        perioddata = [(1.0, 1, 1.0)]
    else:
        perioddata = [(year, nstp, 1.0)] * 2
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    for name in ("fresh", "salt"):
        f = 1.0 + drho if name == "salt" else 1.0
        gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions="newton")
        flopy.mf6.ModflowGwfdis(
            gwf, nlay=1, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=top, botm=bot
        )
        flopy.mf6.ModflowGwfic(gwf, strt=hf0 if name == "fresh" else hs0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=f * k)
        sto = {"steady_state": {0: True}} if steady[idx] else {"transient": {0: True}}
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, sy=sy, ss=ss, **sto)
        if name == "fresh":
            cond = k * (top - bot) / (0.5 * delr)
            flopy.mf6.ModflowGwfghb(
                gwf,
                stress_period_data={0: [((0, 0, j), hf0, cond) for j in (0, ncol - 1)]},
            )
        else:
            flopy.mf6.ModflowGwfwel(
                gwf, stress_period_data={0: [((0, 0, jwell), qwell)], 1: []}
            )
        flopy.mf6.ModflowGwfswi(
            gwf, relative_density_difference=drho, zeta_filerecord=f"{name}.zta"
        )
        # the interface is saved with the head, at the end of each period
        flopy.mf6.ModflowGwfoc(
            gwf,
            head_filerecord=f"{name}.hds",
            saverecord=[("HEAD", "LAST")],
            printrecord=[("BUDGET", "LAST")],
        )
    flopy.mf6.ModflowSwiswi(
        sim,
        exgtype="SWI6-SWI6",
        exgmnamea="fresh",
        exgmnameb="salt",
        zero_zone_thickness=True,
    )
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        no_ptcrecord=["ALL"],
        outer_dvclose=1.0e-7,
        outer_maximum=500 if not steady[idx] else 50,
        inner_maximum=300,
        inner_dvclose=1.0e-9,
        rcloserecord=[1.0e-7, "strict"],
        linear_acceleration="bicgstab",
        preconditioner_levels=5,
        preconditioner_drop_tolerance=1.0e-4,
        reordering_method="rcm",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
    )
    sim.register_ims_package(ims, ["fresh", "salt"])
    return sim, None


def check_output(idx, test):
    if steady[idx]:
        lst = (test.workspace / "mfsim.lst").read_text()
        assert "convergence failure" in lst, (
            "steady injection with no outlet should not converge"
        )
        return
    injected = qwell * year
    zf = flopy.utils.HeadFile(test.workspace / "fresh.zta", text="zeta")
    for t in (year, 2.0 * year):
        thk = np.clip(zf.get_data(totim=t)[0, 0], bot, top) - bot
        volume = sy * thk.sum() * delr
        assert np.isclose(volume, injected, rtol=1.0e-3), (
            f"saltwater volume {volume:.4f} m3 at time {t}, injected {injected:.4f}"
        )
    for name in ("fresh", "salt"):
        lines = (test.workspace / f"{name}.lst").read_text().splitlines()
        disc = [ln for ln in lines if "PERCENT DISCREPANCY" in ln]
        assert disc, f"no budget in {name}.lst"
        for ln in disc:
            rate, cum = float(ln.split()[3]), float(ln.split()[7])
            assert abs(rate) < 0.01 and abs(cum) < 0.01, f"{name}: {ln.strip()}"


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=steady[idx],
    )
    test.run()
