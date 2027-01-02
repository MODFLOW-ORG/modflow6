"""
Test the SWI Package with a saltwater head that changes with time, with ATS,
and on a DISV grid.

Cases:
  - swi-slr-conv, swi-slr-conf : single-fluid strip island with convertible or
      confined cells. After 100 years, sea level (the TVG saltwater head and the
      GHB heads) steps up by 0.5 m, which is more than the freshwater head at
      the center of the island. Backtracking is needed for this simulation to
      converge.
  - swi-slr-ats : the same island with smaller changes in sea level, with ATS
      and an outer iteration limit that fails the first try of the time step in
      which sea level changes. The saltwater head must be restored before the
      time step is tried again.
  - swi-disv : two-fluid cross section on a DISV grid, which must give the same
      heads as the equivalent DIS grid.

Checks for the sea-level cases:
  - The model budget closes in every time step.
  - The storage flow of the SWI Package, summed over the simulation, is equal to
    the change in the volume of the saltwater zone multiplied by specific yield.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework

cases = ["swi-slr-conv", "swi-slr-conf", "swi-slr-ats", "swi-disv"]

alphaf, alphas = 40.0, 41.0
sy = 0.2
# strip island
ncol, delr = 20, 50.0
top, botm = 10.0, -40.0
strt = 0.2
sealevel = {
    "swi-slr-conv": [0.0, 0.5],
    "swi-slr-conf": [0.0, 0.5],
    "swi-slr-ats": [0.0, 0.2, 0.1, 0.3],
}
OUTER_MAXIMUM_ATS = 7


def add_ims(sim, outer_maximum=500):
    return flopy.mf6.ModflowIms(
        sim,
        outer_maximum=outer_maximum,
        outer_dvclose=1.0e-7,
        inner_maximum=200,
        inner_dvclose=1.0e-9,
        rcloserecord=1.0e-6,
        linear_acceleration="bicgstab",
        no_ptcrecord="all",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
    )


def build_island(name, ws):
    sl = sealevel[name]
    ats = name == "swi-slr-ats"
    ict = 0 if name == "swi-slr-conf" else 1
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name="mf6")
    if ats:
        perioddata = [(365.0, 1, 1.0)] * len(sl)
    else:
        perioddata = [(36500.0, 20, 1.0), (365.0, 10, 1.0)]
    tdis = flopy.mf6.ModflowTdis(sim, nper=len(sl), perioddata=perioddata)
    if ats:
        tdis.ats.initialize(
            maxats=len(sl),
            perioddata=[(k, 365.0, 1.0e-3, 365.0, 2.0, 5.0) for k in range(len(sl))],
        )
    add_ims(sim, OUTER_MAXIMUM_ATS if ats else 500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton")
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=ict, k=20.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=ict, ss=0.0, sy=sy, transient={0: True})
    swi = flopy.mf6.ModflowGwfswi(gwf, tvg6_filerecord="gwf.swi.tvg")
    swi.tvg.initialize(
        auxiliary=["saltwater_head"], aux={k: [v] for k, v in enumerate(sl)}
    )
    ghb = {
        k: [[(0, 0, j), v + 0.01, 100.0] for j in (0, ncol - 1)]
        for k, v in enumerate(sl)
    }
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=1.0e-3)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budgetcsv_filerecord="gwf.bud.csv",
        saverecord=[("HEAD", "LAST")],
    )
    return sim


def build_section(ws, disv):
    """Two-fluid cross section with three layers and ten columns"""
    nlay, nc = 3, 10
    tp, bt = 0.0, [-10.0, -20.0, -30.0]
    sim = flopy.mf6.MFSimulation(sim_name="swi-disv", sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(3650.0, 10, 1.0)])
    ims = add_ims(sim)

    def cell(k, j):
        return (k, j) if disv else (k, 0, j)

    for name in ("fresh", "salt"):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions="newton")
        if disv:
            flopy.mf6.ModflowGwfdisv(
                gwf, **get_disv_kwargs(nlay, 1, nc, 20.0, 1.0, tp, bt)
            )
        else:
            flopy.mf6.ModflowGwfdis(
                gwf, nlay=nlay, nrow=1, ncol=nc, delr=20.0, delc=1.0, top=tp, botm=bt
            )
        fresh = name == "fresh"
        flopy.mf6.ModflowGwfic(gwf, strt=0.3 if fresh else 0.0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=5.0, k33=0.5)
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, sy=sy, transient=True)
        flopy.mf6.ModflowGwfswi(gwf)
        # sea along the left side, inflow of freshwater from the right side
        ghb = [
            [cell(k, 0), (5.0 + 10.0 * k) / alphaf if fresh else 0.0, 50.0]
            for k in range(nlay)
        ]
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
        if fresh:
            flopy.mf6.ModflowGwfwel(
                gwf, stress_period_data=[[cell(k, nc - 1), 0.1] for k in range(nlay)]
            )
        flopy.mf6.ModflowGwfoc(
            gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "ALL")]
        )
    flopy.mf6.ModflowSwiswi(
        sim, exgtype="SWI6-SWI6", exgmnamea="fresh", exgmnameb="salt"
    )
    sim.register_ims_package(ims, ["fresh", "salt"])
    return sim


def build_models(idx, test):
    name = cases[idx]
    if name == "swi-disv":
        return build_section(test.workspace, disv=True), None
    return build_island(name, test.workspace), None


def check_island(name, ws):
    df = pd.read_csv(ws / "gwf.bud.csv")
    imbalance = (df["TOTAL_IN"] - df["TOTAL_OUT"]).abs().max()
    assert imbalance < 1.0e-6 * df["TOTAL_IN"].max(), imbalance

    if name == "swi-slr-ats":
        # the first try of the step in which sea level rises must have failed
        lst = (ws / "mfsim.lst").read_text()
        assert "Failed solution for step 1 and period 2" in lst

    def salt_thickness(hf, hs):
        zeta = -alphaf * hf + alphas * hs
        if name != "swi-slr-conf":
            zeta = np.minimum(zeta, hf)
        return np.clip(zeta, botm, top) - botm

    sl = sealevel[name]
    head = flopy.utils.HeadFile(ws / "gwf.hds").get_alldata()[:, 0, 0, :]
    change = salt_thickness(head[-1], sl[-1]) - salt_thickness(strt, sl[0])
    # saltwater that moves into a cell displaces freshwater
    expected = sy * delr * change.sum()
    dt = np.diff(df["time"], prepend=0.0)
    released = ((df["STORAGE(SWI)_IN"] - df["STORAGE(SWI)_OUT"]) * dt).sum()
    print(f"saltwater volume change {expected}, SWI storage {released}")
    np.testing.assert_allclose(released, expected, rtol=1.0e-4)


def check_section(test):
    ws = test.workspace
    ws_dis = ws / "dis"
    sim = build_section(ws_dis, disv=False)
    sim.exe_name = test.targets["mf6"]
    sim.write_simulation(silent=True)
    success, _ = sim.run_simulation(silent=True)
    assert success, "the DIS model failed"
    heads = {}
    for name in ("fresh", "salt"):
        h, h_dis = (
            flopy.utils.HeadFile(w / f"{name}.hds").get_alldata().reshape(10, 3, 10)
            for w in (ws, ws_dis)
        )
        np.testing.assert_allclose(h, h_dis, atol=1.0e-6)
        heads[name] = h[-1]
    # the interface is within the grid
    zeta = -alphaf * heads["fresh"] + alphas * heads["salt"]
    assert ((zeta > -30.0) & (zeta < 0.0)).any()


def check_output(idx, test):
    name = cases[idx]
    if name == "swi-disv":
        check_section(test)
    else:
        check_island(name, test.workspace)


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
    )
    test.run()
