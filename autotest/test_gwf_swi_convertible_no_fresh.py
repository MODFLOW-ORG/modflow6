"""
Convertible cell whose freshwater head falls below the saltwater head.

One active cell (a second cell with negligible conductivity keeps the grid
two cells wide), top 10 m, bottom -20 m, specific yield 0.2, no specific
storage, unit area. The freshwater head starts at 0.1 m and the saltwater
head is 0 m, so the interface is at -4 m and the cell holds
0.2 x (0.1 + 4) = 0.82 m3 of freshwater. A drain at -0.5 m pulls the
freshwater head below the saltwater head, so the cell loses all of its
freshwater.

In a convertible cell the saltwater zone cannot extend above the water
table. The saturated cell fractions used to be calculated from the interface
alone, which rises above the water table once the freshwater head is below
the saltwater head, so the freshwater model released 2.92 m3 (saltwater
filling the cell to its top) and the saltwater model took up 2.8 m3. The
drain must remove exactly the freshwater that was in the cell, and in the
two-fluid case the saltwater model must take up saltwater only up to the
saltwater head, 0.2 x (0 + 4) = 0.8 m3.

swi1f-cvt  single-fluid, saltwater head prescribed at 0 m
swi2f-cvt  two-fluid, saltwater head held at 0 m by a GHB
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

cases = ["swi1f-cvt", "swi2f-cvt"]

sy, top, bot = 0.2, 10.0, -20.0
hf0 = 0.1
perlen, nstp = 10.0, 10


def build_models(idx, test):
    name = cases[idx]
    twofluid = name.startswith("swi2f")
    sim = flopy.mf6.MFSimulation(sim_name="swi", sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, nstp, 1.0)])
    ims = flopy.mf6.ModflowIms(
        sim,
        print_option="summary",
        outer_maximum=200,
        inner_maximum=100,
        outer_dvclose=1.0e-9,
        inner_dvclose=1.0e-10,
        linear_acceleration="bicgstab",
        backtracking_number=20,
        backtracking_tolerance=1.05,
        backtracking_reduction_factor=0.1,
        backtracking_residual_limit=0.002,
    )
    names = ["freshwater", "saltwater"] if twofluid else ["freshwater"]
    for mname in names:
        salt = mname == "saltwater"
        gwf = flopy.mf6.ModflowGwf(
            sim, modelname=mname, newtonoptions="newton", save_flows=True
        )
        flopy.mf6.ModflowGwfdis(
            gwf, nlay=1, nrow=1, ncol=2, delr=1.0, delc=1.0, top=top, botm=bot
        )
        flopy.mf6.ModflowGwfic(gwf, strt=0.0 if salt else hf0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0e-12)
        flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=sy, transient=True)
        flopy.mf6.ModflowGwfswi(gwf)
        if salt:
            flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[0, 0, 0, 0.0, 1.0e3]])
        else:
            flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[[0, 0, 0, -0.5, 1.0]])
        flopy.mf6.ModflowGwfoc(gwf, budgetcsv_filerecord=f"{mname}.bud.csv")
    if twofluid:
        flopy.mf6.ModflowSwiswi(
            sim, exgtype="SWI6-SWI6", exgmnamea="freshwater", exgmnameb="saltwater"
        )
    sim.register_ims_package(ims, names)
    return sim, None


def cumulative(df, prefix, direction):
    dt = perlen / nstp
    cols = [c for c in df.columns if c.startswith(prefix) and c.endswith(direction)]
    return float((df[cols].sum(axis=1) * dt).sum())


def check_output(idx, test):
    ws = test.workspace
    fresh = pd.read_csv(ws / "freshwater.bud.csv")
    drained = cumulative(fresh, "DRN", "_OUT")
    available = sy * (hf0 + 40.0 * hf0)
    print(f"drain outflow {drained:.6f}, freshwater in the cell {available:.6f}")
    assert np.isclose(drained, available, rtol=1.0e-4), (
        f"drain removed {drained:.4f} m3 from a cell holding {available:.4f} m3"
    )
    if cases[idx].startswith("swi2f"):
        salt = pd.read_csv(ws / "saltwater.bud.csv")
        uptake = cumulative(salt, "STORAGE(SWI)", "_OUT") - cumulative(
            salt, "STORAGE(SWI)", "_IN"
        )
        expected = sy * (0.0 + 4.0)
        print(f"saltwater storage uptake {uptake:.6f}, expected {expected:.6f}")
        assert np.isclose(uptake, expected, rtol=1.0e-4), (
            f"saltwater took up {uptake:.4f} m3, expected {expected:.4f} m3"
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
