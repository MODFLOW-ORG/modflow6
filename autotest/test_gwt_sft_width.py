"""
Test that a change in reach width or cross section does not create or remove
solute mass in SFT, with the SFR STORAGE option.

Three reaches, not connected to the aquifer, start without solute and receive
an inflow with a concentration of one; the width doubles at the start of
period 2. In every time step the old reach volume SFT derives from the SFR
storage term must equal the VOLUME reported at the end of the previous step,
and the SFT storage term must equal the change in the solute mass of the reach.

Cases:
  - sft-kwid    : kinematic-wave routing, rectangular reaches.
  - sft-kwid-xs : kinematic-wave routing, reaches with a cross section.
  - sft-kwid-cr : kinematic-wave routing, rectangular reaches, with time
                  steps long enough for Courant numbers above one.
  - sft-twid    : TVD scheme, rectangular reaches.
  - sft-twid-xs : TVD scheme, reaches with a cross section.
  - sft-kwid-tab : kinematic-wave routing; a cross-section table with a wider
                   channel bottom replaces the first one in period 2 instead
                   of the width change.
  - sft-twid-tab : as sft-kwid-tab, with the TVD scheme.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "sft-kwid",
    "sft-kwid-xs",
    "sft-kwid-cr",
    "sft-twid",
    "sft-twid-xs",
    "sft-kwid-tab",
    "sft-twid-tab",
]

nper = 2
nreach = 3
rlen = 1000.0
wid1, wid2 = 10.0, 20.0
slope = 1.0e-3
man = 0.03
inflow = 1.0
cinflow = 1.0
nstp = 10
rtp = 10.0
d0 = 0.25
# cross-section fractions of the width and heights
xs_table = [
    (0.0, 1.0),
    (0.25, 0.25),
    (0.4, 0.0),
    (0.6, 0.0),
    (0.75, 0.25),
    (1.0, 1.0),
]
# the replacement cross section has a wider channel bottom
xs_table2 = [
    (0.0, 1.0),
    (0.1, 0.25),
    (0.2, 0.0),
    (0.8, 0.0),
    (0.9, 0.25),
    (1.0, 1.0),
]


def time_step(name):
    # Courant numbers are near 0.07 for the short steps, and above one for
    # the long steps before and after the width change
    return 3000.0 if name.endswith("-cr") else 100.0


def build_models(idx, test):
    name = cases[idx]
    delt = time_step(name)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim,
        time_units="seconds",
        nper=nper,
        perioddata=[(nstp * delt, nstp, 1.0)] * nper,
    )

    # the aquifer has no stresses, so the head stays at its starting value
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(
        gwf, length_units="meters", nlay=1, nrow=1, ncol=1, top=100.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, transient={0: True})

    # <ifno> <cellid> <rlen> <rwid> <rgrd> <rtp> <rbth> <rhk> <man> <ncon>
    #        <ustrf> <ndv>
    packagedata = []
    for n in range(nreach):
        ncon = int(n > 0) + int(n < nreach - 1)
        packagedata.append(
            (n, -1, -1, -1, rlen, wid1, slope, rtp, 1.0, 0.0, man, ncon, 1.0, 0)
        )
    connectiondata = [[0, -1], [1, 0, -2], [2, 1]]
    perioddata = {0: [(0, "inflow", inflow)]}
    if name.endswith("-xs") or name.endswith("-tab"):
        tab = "gwf.sfr.tab"
        flopy.mf6.ModflowUtlsfrtab(
            gwf,
            nrow=len(xs_table),
            ncol=2,
            table=xs_table,
            filename=tab,
            pname="tab1",
        )
        perioddata[0] += [(n, "cross_section", tab) for n in range(nreach)]
    if name.endswith("-tab"):
        tab2 = "gwf.sfr2.tab"
        flopy.mf6.ModflowUtlsfrtab(
            gwf,
            nrow=len(xs_table2),
            ncol=2,
            table=xs_table2,
            filename=tab2,
            pname="tab2",
        )
        perioddata[1] = [(n, "cross_section", tab2) for n in range(nreach)]
    else:
        perioddata[1] = [(n, "width", wid2) for n in range(nreach)]
    # ATS_COURANT selects the TVD scheme
    ats_courant = 1.0 if "-twid" in name else None
    flopy.mf6.ModflowGwfsfr(
        gwf,
        storage=True,
        ats_courant=ats_courant,
        initialstages=[(n, rtp + d0) for n in range(nreach)],
        unit_conversion=1.0,
        nreaches=nreach,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata=perioddata,
        budget_filerecord="gwf.sfr.cbc",
        pname="sfr",
    )
    # package budget files are saved only with a model budget file
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")]
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", filename="gwt.ims")
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(
        gwt, length_units="meters", nlay=1, nrow=1, ncol=1, top=100.0, botm=0.0
    )
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    # SFR is a flow boundary; its solute is handled by SFT
    flopy.mf6.ModflowGwtssm(gwt)
    sft = flopy.mf6.ModflowGwtsft(
        gwt,
        flow_package_name="sfr",
        packagedata=[(n, 0.0) for n in range(nreach)],
        reachperioddata=[(0, "inflow", cinflow)],
        budget_filerecord="gwt.sft.cbc",
    )
    sft.obs.initialize(
        filename="gwt.sft.obs",
        continuous={
            ("gwt.sft.bsv", "binary"): [
                (f"c{n}", "concentration", (n,)) for n in range(nreach)
            ]
        },
    )
    flopy.mf6.ModflowGwtoc(
        gwt, budget_filerecord="gwt.cbc", saverecord=[("BUDGET", "ALL")]
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim, None


def check_output(idx, test):
    ws = test.workspace
    sfr = flopy.utils.CellBudgetFile(ws / "gwf.sfr.cbc")
    sft = flopy.utils.CellBudgetFile(ws / "gwt.sft.cbc")
    obs = flopy.utils.Mf6Obs(ws / "gwt.sft.bsv", isBinary=True).get_data()
    times = obs["totim"]
    qsto = np.array([r["q"] for r in sfr.get_data(text="STORAGE")])
    volume = np.array([r["VOLUME"] for r in sfr.get_data(text="STORAGE")])
    msto = np.array([r["q"] for r in sft.get_data(text="STORAGE")])
    conc = np.array(
        [[obs[f"C{n}"][k] for n in range(nreach)] for k in range(times.size)]
    )
    assert qsto.shape == (times.size, nreach)
    assert np.any(conc[-1] > 0.1), "no solute reached the last reach"

    for k in range(1, times.size):
        t = times[k]
        dt = t - times[k - 1]
        for n in range(nreach):
            # the old volume SFT derives from the SFR storage term
            vold = volume[k, n] + qsto[k, n] * dt
            assert np.isclose(vold, volume[k - 1, n], rtol=1e-10), (
                f"reach {n + 1}, time {t}: old volume {vold} is not the volume "
                f"at the end of the previous step {volume[k - 1, n]}"
            )
            # solute released from storage
            released = volume[k - 1, n] * conc[k - 1, n] - volume[k, n] * conc[k, n]
            assert np.isclose(msto[k, n] * dt, released, rtol=1e-6, atol=1e-6), (
                f"reach {n + 1}, time {t}: solute released {msto[k, n] * dt} is "
                f"not the change in solute mass {released}"
            )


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
