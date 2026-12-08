"""
Tests that a GWT model can read the GWF model's binary grid
file via the FMI package's GWFGRID entry, and that FMI stops
with an error when the GWF files do not match the GWT grid.

Cases:
  - gwtfmi04     : GWT reads the grid, budget, and head files.
  - gwtfmi04idm  : the IDOMAIN arrays differ; the grid file check is an
                   error (xfail).
  - gwtfmi04usg  : GWF and GWT use the same DISU grid; GWT reads the grid,
                   budget, and head files.
  - gwtfmi04con  : GWF uses DISU and GWT has two cells disconnected; the
                   grid file connection check is an error (xfail).
  - gwtfmi04nogr : the IDOMAIN arrays differ and there is no grid file; the
                   budget file connection and active cell count checks are
                   errors (xfail).
  - gwtfmi04cell : a different cell is inactive in each model, so the number
                   of connections matches; the budget file active cell check
                   is an error (xfail).
  - gwtfmi04hds  : GWT has one column fewer than GWF; the head file check is
                   an error (xfail).
  - gwtfmi04typ  : GWT uses DISU and the grid file is for DIS; the grid type
                   check is an error (xfail).
  - gwtfmi04shp  : GWT has 2 rows of 5 columns, the same number of cells as
                   GWF; the grid file dimension check is an error (xfail).
"""

import flopy
import numpy as np
import pytest
from flopy.utils.gridutil import get_disu_kwargs
from framework import TestFramework

simname = "gwtfmi04"
cases = [
    simname,
    f"{simname}idm",
    f"{simname}usg",
    f"{simname}con",
    f"{simname}nogr",
    f"{simname}cell",
    f"{simname}hds",
    f"{simname}typ",
    f"{simname}shp",
]

# text expected in the GWT listing for the cases that are errors
errors = {
    f"{simname}idm": ("do not have the same discretization",),
    f"{simname}con": ("flow model and GWT model GWTFMI04CON_GWT do not have",),
    f"{simname}nogr": ("flow model connections", "active flow model cells"),
    f"{simname}cell": (
        "Cell (1,1,6) is active in the flow model but not in GWT model",
        "Cells active in the flow model but not in GWT model",
    ),
    f"{simname}hds": ("values in each time step",),
    f"{simname}typ": ("grid file is for a DIS grid and GWT model",),
    f"{simname}shp": ("grid file dimensions differ from the dimensions of GWT",),
}

# cases with a DISU flow model
disu_gwf = (f"{simname}usg", f"{simname}con")

# cases that do not give FMI the grid file
nogrid = (f"{simname}nogr", f"{simname}cell", f"{simname}hds")

nlay, nrow, ncol = 1, 1, 10
delr = delc = 1.0
top = 1.0
botm = [0.0]
nper = 2
tdis_pd = [(5.0, 5, 1.0)] * nper
porosity = 0.1


def get_model_name(name, mdl):
    return f"{name}_{mdl}"


def build_gwf_sim(name, ws, mf6):
    gwf_name = get_model_name(name, "gwf")
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=nper, perioddata=tdis_pd)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    idomain = np.ones((nlay, nrow, ncol), dtype=int)
    if name == f"{simname}cell":
        idomain[0, 0, 2] = 0
    if name in disu_gwf:
        flopy.mf6.ModflowGwfdisu(gwf, **row_disu())
    else:
        flopy.mf6.ModflowGwfdis(
            gwf,
            nlay=nlay,
            nrow=nrow,
            ncol=ncol,
            delr=delr,
            delc=delc,
            top=top,
            botm=botm,
            idomain=idomain,
        )
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        save_specific_discharge=True,
        save_saturation=True,
    )
    if name in disu_gwf:
        chd_spd = {0: [[(0,), 1.0, 1.0], [(ncol - 1,), 0.0, 0.0]]}
    else:
        chd_spd = {0: [[(0, 0, 0), 1.0, 1.0], [(0, 0, ncol - 1), 0.0, 0.0]]}
    flopy.mf6.ModflowGwfchd(
        gwf,
        pname="CHD-1",
        stress_period_data=chd_spd,
        auxiliary=["concentration"],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwf_name}.bud",
        head_filerecord=f"{gwf_name}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def row_disu():
    """DISU input for the grid, with the vertices specific discharge needs."""
    return get_disu_kwargs(
        nlay, nrow, ncol, delr, delc, top, botm, return_vertices=True
    )


def disconnected_disu():
    """DISU input for the GWT grid with cells 5 and 6 not connected."""
    d = get_disu_kwargs(nlay, nrow, ncol, delr, delc, top, botm)
    cut = (4, 5)
    iac, ja, ihc, cl12, hwva = [], [], [], [], []
    ipos = 0
    for n in range(d["nodes"]):
        count = 0
        for i in range(ipos, ipos + d["iac"][n]):
            if (n, d["ja"][i]) in (cut, cut[::-1]):
                continue
            ja.append(d["ja"][i])
            ihc.append(d["ihc"][i])
            cl12.append(d["cl12"][i])
            hwva.append(d["hwva"][i])
            count += 1
        ipos += d["iac"][n]
        iac.append(count)
    d.update(nja=len(ja), iac=iac, ja=ja, ihc=ihc, cl12=cl12, hwva=hwva)
    return d


def build_gwt_sim(name, gwf_ws, gwt_ws, mf6):
    gwf_name = get_model_name(name, "gwf")
    gwt_name = get_model_name(name, "gwt")
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=gwt_ws, exe_name=mf6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=nper, perioddata=tdis_pd)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname=gwt_name, save_flows=True)
    if name in (f"{simname}usg", f"{simname}typ"):
        flopy.mf6.ModflowGwtdisu(gwt, **row_disu())
    elif name == f"{simname}con":
        flopy.mf6.ModflowGwtdisu(gwt, **disconnected_disu())
    else:
        nr, nc = nrow, ncol
        if name == f"{simname}hds":
            nc = ncol - 1
        elif name == f"{simname}shp":
            nr, nc = 2, ncol // 2
        idomain = np.ones((nlay, nr, nc), dtype=int)
        if name in (f"{simname}idm", f"{simname}nogr", f"{simname}cell"):
            idomain[0, 0, ncol // 2] = 0
        flopy.mf6.ModflowGwtdis(
            gwt,
            nlay=nlay,
            nrow=nr,
            ncol=nc,
            delr=delr,
            delc=delc,
            top=top,
            botm=botm,
            idomain=idomain,
        )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=porosity)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    grb = f"{gwf_name}.disu.grb" if name in disu_gwf else f"{gwf_name}.dis.grb"
    pd = [
        ("GWFGRID", gwf_ws / grb, None),
        ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud", None),
        ("GWFHEAD", gwf_ws / f"{gwf_name}.hds", None),
    ]
    if name in nogrid:
        pd = pd[1:]
    flopy.mf6.ModflowGwtfmi(gwt, packagedata=pd)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(
        gwt,
        budget_filerecord=f"{gwt_name}.bud",
        concentration_filerecord=f"{gwt_name}.ucn",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_models(idx, test):
    gwf_ws = test.workspace / "gwf"
    gwt_ws = test.workspace / "gwt"
    gwf_sim = build_gwf_sim(test.name, gwf_ws, test.targets["mf6"])
    gwt_sim = build_gwt_sim(test.name, gwf_ws, gwt_ws, test.targets["mf6"])
    return gwf_sim, gwt_sim


def check_output(idx, test):
    if test.name in errors:
        buff = " ".join(" ".join(test.buffs[1]).split())
        for text in errors[test.name]:
            assert text in buff, f"expected: {text}"
        return

    gwt_name = get_model_name(test.name, "gwt")
    fpth = test.workspace / "gwt" / f"{gwt_name}.ucn"
    conc = flopy.utils.HeadFile(
        fpth, precision="double", text="CONCENTRATION"
    ).get_alldata()

    # solute should have entered the domain and stay bounded
    assert conc[-1].max() > 0.0
    assert np.all(conc >= 0.0)
    assert np.all(conc <= 1.0 + 1.0e-6)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        xfail=[False, name in errors],
    )
    test.run()
