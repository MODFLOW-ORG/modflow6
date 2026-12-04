"""
NetCDF export and input of CSUB GRIDDATA arrays.

A two-layer model with coarse-grained CSUB storage is run in validate mode
with EXPORT_ARRAY_NETCDF, which writes the CSUB GRIDDATA arrays (CG_SKE_CR,
CG_THETA, SGM, SGS) to the model NetCDF file. The arrays in the file are
compared with the FloPy arrays, then the simulation is run reading them
from the file (NETCDF keyword) and its heads and compaction compared with
those of the same simulation run with text input.
"""

import re
import shutil

import flopy
import numpy as np
import pytest
from framework import TestFramework

xa = pytest.importorskip("xarray")
xu = pytest.importorskip("xugrid")
nc = pytest.importorskip("netCDF4")

cases = ["csub_nc"]

nlay, nrow, ncol = 2, 3, 4
top = 10.0
botm = [0.0, -10.0]
shape3d = (nlay, nrow, ncol)
ncells = nlay * nrow * ncol

# distinct per-cell values, so a misplaced value or layer shows; SGM and
# SGS well away from CSUB's defaults (1.7, 2.0), which it uses without
# error if they aren't read
frac = np.arange(ncells, dtype=float).reshape(shape3d) / ncells
csub_arrays = {
    "cg_ske_cr": 1.0e-5 * (1.0 + frac),
    "cg_theta": 0.20 + 0.10 * frac,
    "sgm": 1.90 + 0.40 * frac,
    "sgs": 2.40 + 0.40 * frac,
}


def build_models(idx, test, export):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (100.0, 5, 1.2)])
    flopy.mf6.ModflowIms(
        sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=10.0, delc=10.0, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=[5.0, 1.0])
    # CSUB provides the storage
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=0, ss=0.0, sy=0.0, steady_state={0: True}, transient={1: True}
    )
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[[(k, i, 0), top] for k in range(nlay) for i in range(nrow)],
    )
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(1, 1, ncol - 1), -20.0]]})
    flopy.mf6.ModflowGwfcsub(
        gwf,
        ninterbeds=0,
        compaction_filerecord=f"{name}.comp.bin",
        export_array_netcdf=True,
        **csub_arrays,
    )
    flopy.mf6.ModflowGwfoc(
        gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "ALL")]
    )

    fname = f"{name}.{export}.nc"
    if export == "ugrid":
        gwf.name_file.nc_mesh2d_filerecord = fname
    elif export == "structured":
        gwf.name_file.nc_structured_filerecord = fname
    return sim, None


def exported_array(ds, tag, export):
    """A CSUB array from the exported file, shaped (nlay, nrow, ncol)."""
    if export == "structured":
        return np.asarray(ds[f"csub_{tag}"].data)
    return np.stack(
        [np.asarray(ds[f"csub_{tag}_l{k + 1}"].data) for k in range(nlay)]
    ).reshape(shape3d)


def read_from_netcdf(ws, name, export):
    """Make the model read its CSUB arrays from the exported file."""
    tag = "NETCDF_MESH2D" if export == "ugrid" else "NETCDF_STRUCTURED"
    nam = ws / f"{name}.nam"
    text = nam.read_text()
    text, n = re.subn(
        rf"(?im)^\s*{tag}\s+FILEOUT\s+\S+\s*$",
        f"  {tag}  FILEOUT  {name}.nc\n  NETCDF  FILEIN  {name}.{export}.nc",
        text,
    )
    assert n == 1, "no NetCDF export option in the name file"
    nam.write_text(text)

    csub = ws / f"{name}.csub"
    text = csub.read_text()
    griddata = "BEGIN griddata\n" + "".join(f"  {t}  NETCDF\n" for t in csub_arrays)
    text, n = re.subn(r"(?is)BEGIN\s+griddata\b.*?(?=END\s+griddata)", griddata, text)
    assert n == 1, "no GRIDDATA block in the CSUB file"
    text = re.sub(r"(?im)^\s*EXPORT_ARRAY_NETCDF\s*\n", "", text)
    csub.write_text(text)


def check_output(idx, test, export):
    name = cases[idx]
    ws = test.workspace

    # the exported arrays are the FloPy arrays
    fpth = ws / f"{name}.{export}.nc"
    with nc.Dataset(fpth) as ds:
        for tag in csub_arrays:
            var = f"csub_{tag}" if export == "structured" else f"csub_{tag}_l1"
            assert var in ds.variables, f"{var} not exported"
            assert ds.variables[var].getncattr("modflow_input").lower() == (
                f"{name}/csub/{tag}"
            )
    xds = (
        xa.open_dataset(fpth)
        if export == "structured"
        else (xu.open_dataset(fpth).ugrid.to_dataset())
    )
    csub = test.sims[0].get_model(name).csub
    for tag, expected in csub_arrays.items():
        assert np.allclose(getattr(csub, tag).array, expected)
        assert np.allclose(exported_array(xds, tag, export), expected), (
            f"exported {tag} differs from the FloPy array"
        )
    xds.close()

    # the same simulation with text input
    ascii_ws = ws / "ascii"
    shutil.copytree(
        ws, ascii_ws, ignore=shutil.ignore_patterns("*.nc", "*.lst", "*.bin", "*.hds")
    )
    success, _ = flopy.run_model(
        test.targets["mf6"], ascii_ws / "mfsim.nam", model_ws=ascii_ws, report=True
    )
    assert success, "text input run failed"

    # with the CSUB arrays read from NetCDF
    read_from_netcdf(ws, name, export)
    success, _ = flopy.run_model(
        test.targets["mf6"], ws / "mfsim.nam", model_ws=ws, report=True
    )
    assert success, "NetCDF input run failed"
    assert "NETCDF" in (ws / f"{name}.csub").read_text()

    for fname, text in (
        (f"{name}.hds", "HEAD"),
        (f"{name}.comp.bin", "CSUB-COMPACTION"),
    ):
        a = flopy.utils.HeadFile(ascii_ws / fname, text=text).get_alldata()
        b = flopy.utils.HeadFile(ws / fname, text=text).get_alldata()
        assert a.shape == b.shape, f"{fname}: shape {a.shape} != {b.shape}"
        assert np.allclose(a, b, rtol=0.0, atol=1e-10), f"{fname} differs"
    # compaction happened, so the arrays mattered
    comp = flopy.utils.HeadFile(ws / f"{name}.comp.bin", text="CSUB-COMPACTION")
    assert np.abs(comp.get_alldata()[-1]).max() > 0.0, "no compaction"


@pytest.mark.netcdf
@pytest.mark.parametrize("idx, name", list(enumerate(cases)))
@pytest.mark.parametrize("export", ["ugrid", "structured"])
def test_mf6model(idx, name, function_tmpdir, targets, export):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t, export),
        check=lambda t: check_output(idx, t, export),
        targets=targets,
        cargs=["--mode=validate"],
    )
    test.run()
