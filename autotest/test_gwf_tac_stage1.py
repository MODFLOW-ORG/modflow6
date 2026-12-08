"""
Tests TAC with CHD, and the errors for what TAC does not yet support.

A row of five confined cells, 100 m on each side and 10 m thick, with specific
storage and constant heads of 6 m at both ends; three stress periods of one
1-day time step. The TAC cell is cell 3.

Cases:
  - tac-chd          : cell 3 is inactive in period 2 and reactivated with HEAD
                       9 m in period 3, when a second CHD package starts
                       listing it at 7 m; it takes the CHD head, its
                       saturation is restored, and DATA-TAC records no water
                       added for it.
  - tac-chdlist-err  : a CHD package lists cell 3 while TAC holds it inactive
                       (xfail).
  - tac-chddeact-err : TAC deactivates a cell a CHD package lists (xfail).
  - tac-csub-err     : TAC in a model with CSUB (xfail).
  - tac-uzf-err      : TAC in a model with UZF (xfail).
  - tac-gwt-err      : a GWF model with TAC coupled to a GWT model (xfail).
  - tac-gwe-err      : a GWF model with TAC coupled to a GWE model (xfail).
  - tac-prt-err      : a GWF model with TAC coupled to a PRT model (xfail).
  - tac-fmi-err      : a GWT model reads the budget file of a GWF model with TAC
                       (the GWF run succeeds, the GWT run is xfail).
  - tac-xt3dexg-err   : a model with TAC joined to another by an exchange that
                       uses XT3D (xfail).
  - tac-prtfmi-err   : as tac-fmi-err, with a PRT model, which reads the file
                       through its own flow model interface.
  - tac-gnc-err      : TAC in a model with GNC (xfail).
  - tac-gncexg-err   : a model with TAC joined to another by an exchange that
                       uses GNC (xfail).
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "tac-chd",
    "tac-chdlist-err",
    "tac-chddeact-err",
    "tac-csub-err",
    "tac-uzf-err",
    "tac-gwt-err",
    "tac-gwe-err",
    "tac-prt-err",
    "tac-fmi-err",
    "tac-prtfmi-err",
    "tac-xt3dexg-err",
    "tac-gnc-err",
    "tac-gncexg-err",
]
nper = 3
ncol = 5
cell = (0, 0, 2)
errors = {
    "tac-chdlist-err": "TAC package holds inactive",
    "tac-chddeact-err": "but a CHD package lists it",
    "tac-csub-err": "cannot yet be used with the CSUB",
    "tac-uzf-err": "cannot yet be used with the UZF",
    "tac-gwt-err": "cannot yet be used with a GWT",
    "tac-gwe-err": "cannot yet be used with a GWE",
    "tac-prt-err": "cannot yet be used with a PRT",
    "tac-fmi-err": "written by a model with a TAC",
    "tac-prtfmi-err": "written by a model with a TAC",
    "tac-xt3dexg-err": "connected with XT3D",
    "tac-gnc-err": "cannot yet be used with the GNC",
    "tac-gncexg-err": "connected with GNC",
}


def add_tdis_ims(sim):
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    return flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        linear_acceleration="BICGSTAB",
    )


def add_gwf(sim, name, gwfname):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    csub = name == "tac-csub-err"
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=0, ss=0.0 if csub else 1e-4, sy=0.0, transient={0: True}
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 6.0], [(0, 0, ncol - 1), 6.0]]
    )
    spd = {1: [[cell, "INACTIVE"]], 2: [[cell, "HEAD", 9.0]]}
    if name == "tac-chd":
        flopy.mf6.ModflowGwfchd(
            gwf,
            stress_period_data={2: [[cell, 7.0]]},
            pname="chd2",
            filename=f"{gwfname}.chd2",
        )
    elif name == "tac-chdlist-err":
        flopy.mf6.ModflowGwfchd(
            gwf,
            stress_period_data={2: [[cell, 7.0]]},
            pname="chd2",
            filename=f"{gwfname}.chd2",
        )
        spd = {1: [[cell, "INACTIVE"]]}
    elif name == "tac-chddeact-err":
        spd = {1: [[(0, 0, 0), "INACTIVE"]]}
    elif name == "tac-csub-err":
        flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=0, cg_ske_cr=1e-5, cg_theta=0.2)
    elif name == "tac-uzf-err":
        flopy.mf6.ModflowGwfuzf(
            gwf,
            nuzfcells=1,
            packagedata=[[0, (0, 0, 1), 1, -1, 0.1, 1.0, 0.05, 0.3, 0.1, 4.0]],
            perioddata={0: [[0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]},
        )
    flopy.mf6.ModflowGwftac(gwf, perioddata=spd)
    # only tac-chd reads the output, and the FMI cases read the budget file
    if name in ("tac-chd", "tac-fmi-err", "tac-prtfmi-err"):
        flopy.mf6.ModflowGwfoc(
            gwf,
            head_filerecord=f"{gwfname}.hds",
            budget_filerecord=f"{gwfname}.cbc",
            saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        )
    return gwf


def add_gwt(sim, gwtname, fmi_file=None):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=gwtname)
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt)
    if fmi_file is not None:
        flopy.mf6.ModflowGwtfmi(gwt, packagedata=[("GWFBUDGET", fmi_file)])
    return gwt


def add_prt(sim, prtname, fmi=False):
    prt = flopy.mf6.ModflowPrt(sim, modelname=prtname)
    flopy.mf6.ModflowPrtdis(
        prt, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=0.3)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (0, 0, 1), 50.0, 50.0, 5.0)],
        perioddata={0: ["FIRST"]},
    )
    if fmi:
        flopy.mf6.ModflowPrtfmi(
            prt,
            packagedata=[
                ("GWFHEAD", "../gwf/gwf.hds"),
                ("GWFBUDGET", "../gwf/gwf.cbc"),
            ],
        )
    return prt


def add_exchange_gnc(sim, gwfgwf, ws):
    """Write the simulation with a GNC file on the exchange: the exchange
    cells, with a contributing cell in gwf. The file is written here, because
    some flopy versions cannot write exchange GNC data, and the test does not
    let the framework overwrite it."""
    sim.write_simulation(silent=True)
    gnc = "exchange.gnc"
    (ws / gnc).write_text(
        "BEGIN DIMENSIONS\n  NUMGNC 1\n  NUMALPHAJ 1\nEND DIMENSIONS\n"
        f"BEGIN GNCDATA\n  1 1 {ncol}  1 1 1  1 1 {ncol - 1}  0.1\nEND GNCDATA\n"
    )
    path = ws / gwfgwf.filename
    text = path.read_text()
    i = text.lower().index("begin options") + len("begin options")
    path.write_text(text[:i] + f"\n  GNC6 FILEIN {gnc}" + text[i:])


def build_models(idx, test):
    name = cases[idx]
    if name == "tac-prtfmi-err":
        sim1 = flopy.mf6.MFSimulation(
            sim_name=name, sim_ws=test.workspace / "gwf", exe_name="mf6"
        )
        add_tdis_ims(sim1)
        add_gwf(sim1, name, "gwf")
        sim2 = flopy.mf6.MFSimulation(
            sim_name=name, sim_ws=test.workspace / "gwt", exe_name="mf6"
        )
        flopy.mf6.ModflowTdis(sim2, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
        add_prt(sim2, "prt", fmi=True)
        flopy.mf6.ModflowEms(sim2)
        return [sim1, sim2]
    if name == "tac-fmi-err":
        gwf_ws = test.workspace / "gwf"
        gwt_ws = test.workspace / "gwt"
        sim1 = flopy.mf6.MFSimulation(sim_name=name, sim_ws=gwf_ws, exe_name="mf6")
        add_tdis_ims(sim1)
        add_gwf(sim1, name, "gwf")
        sim2 = flopy.mf6.MFSimulation(sim_name=name, sim_ws=gwt_ws, exe_name="mf6")
        add_tdis_ims(sim2)
        add_gwt(sim2, "gwt", fmi_file="../gwf/gwf.cbc")
        return [sim1, sim2]

    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    ims = add_tdis_ims(sim)
    add_gwf(sim, name, "gwf")
    if name == "tac-gwt-err":
        add_gwt(sim, "gwt")
        flopy.mf6.ModflowGwfgwt(sim, exgmnamea="gwf", exgmnameb="gwt")
    elif name == "tac-gwe-err":
        gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
        flopy.mf6.ModflowGwedis(
            gwe, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
        )
        flopy.mf6.ModflowGweic(gwe, strt=10.0)
        flopy.mf6.ModflowGweest(
            gwe,
            porosity=0.3,
            heat_capacity_solid=800.0,
            density_solid=2600.0,
            heat_capacity_water=4180.0,
            density_water=1000.0,
            latent_heat_vaporization=2.45e6,
        )
        flopy.mf6.ModflowGwfgwe(sim, exgmnamea="gwf", exgmnameb="gwe")
    elif name == "tac-gnc-err":
        gwf = sim.get_model("gwf")
        flopy.mf6.ModflowGwfgnc(
            gwf, numgnc=1, numalphaj=1, gncdata=[[(0, 0, 1), (0, 0, 2), (0, 0, 3), 0.1]]
        )
    elif name in ("tac-xt3dexg-err", "tac-gncexg-err"):
        xt3d = name == "tac-xt3dexg-err"
        gwf2 = flopy.mf6.ModflowGwf(sim, modelname="gwf2")
        flopy.mf6.ModflowGwfdis(
            gwf2, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
        )
        flopy.mf6.ModflowGwfnpf(gwf2, icelltype=0, k=1.0)
        flopy.mf6.ModflowGwfic(gwf2, strt=6.0)
        flopy.mf6.ModflowGwfoc(gwf2)
        gwfgwf = flopy.mf6.ModflowGwfgwf(
            sim,
            exgmnamea="gwf",
            exgmnameb="gwf2",
            nexg=1,
            exchangedata=[
                [(0, 0, ncol - 1), (0, 0, 0), 1, 50.0, 50.0, 100.0, 0.0, 100.0]
            ],
            auxiliary=["ANGLDEGX", "CDIST"],
            xt3d=xt3d,
        )
        if not xt3d:
            add_exchange_gnc(sim, gwfgwf, test.workspace)

    elif name == "tac-prt-err":
        add_prt(sim, "prt")
        flopy.mf6.ModflowGwfprt(sim, exgmnamea="gwf", exgmnameb="prt")
    if name in ("tac-gwt-err", "tac-gwe-err", "tac-prt-err"):
        # the transport or tracking model gets its own solution
        other = [m for m in sim.model_names if m != "gwf"]
        ims2 = flopy.mf6.ModflowIms(sim, filename="other.ims")
        sim.register_ims_package(ims, ["gwf"])
        sim.register_ims_package(ims2, other)
    return sim


def check_output(idx, test):
    name = cases[idx]
    if name in errors:
        ws = test.workspace
        if name in ("tac-fmi-err", "tac-prtfmi-err"):
            ws = ws / "gwt"
        listing = (ws / "mfsim.lst").read_text()
        assert errors[name] in listing, listing[-600:]
        return
    heads = flopy.utils.HeadFile(test.workspace / "gwf.hds").get_alldata()
    assert heads[1][cell] == 1.0e30
    assert np.isclose(heads[2][cell], 7.0)
    cbc = flopy.utils.CellBudgetFile(test.workspace / "gwf.cbc")
    tac = cbc.get_data(text="DATA-TAC", kstpkper=(0, 2))[0]
    assert list(tac["node"]) == [3] and tac["VOLADDED"][0] == 0.0, tac
    sat = cbc.get_data(text="DATA-SAT", kstpkper=(0, 2))[0]
    assert sat["sat"][sat["node"] == 3][0] == 1.0, sat


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    xfail = name.endswith("-err")
    if name in ("tac-fmi-err", "tac-prtfmi-err"):
        xfail = [False, True]
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=xfail,
        # tac-gncexg-err writes its own exchange files
        overwrite=name != "tac-gncexg-err",
        compare=None,
    )
    test.run()
