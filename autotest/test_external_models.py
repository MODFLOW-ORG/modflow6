import os
import subprocess
from functools import cache
from pathlib import Path
from shutil import copytree

import flopy
import pytest
from compare import (
    Comparison,
    detect_comparison,
    setup_mf5to6,
)
from framework import TestFramework
from modflow_devtools.models import DEFAULT_REGISTRY, LocalRegistry
from packaging.version import Version

# prefixes into the model registry. only relevant for the "official" registry.
# https://modflow-devtools.readthedocs.io/en/latest/md/models.html#model-names
PREFIXES = ["mf6/test", "mf6/large", "mf2005"]
# models to exclude
EXCLUDE = [
    "alt_model",
    "test205_gwtbuy-henrytidal",
    # todo reinstate after 6.9.0 release (embedded lake bottom fix)
    "test045_lake4ss_nr_embedded",
    # todo reinstate after resolving convergence failure
    "test014_NWTP3Low_dev",
    # todo reinstate after updating models, they use the
    # DEV_MODFLOWUSG_UPSTREAM_WEIGHTED_SATURATION option
    # which was removed from NPF in #1655
    "test1002_biscqtg_disv_gnc_nr_dev",
    "test1002_biscqtg_disv_nr_MD_dev",
    "test1002_biscqtg_disv_nr_RCM_dev",
    "test1002_biscqtg_disv_nr_dev",
    # todo remove after deleting this subfolder from the
    # testmodels repo, it duplicates mf2005/testWetDry with
    # a name file pointing to inputs in the parent folder
    "testWetDry/mf2005",
]
# models to exclude, by the end of the name, while the regression binary
# (rebuilt from the last release) is the given version or older; they run
# again once a release includes the change the comparison is sensitive to
EXCLUDE_REGRESSION = {
    # singular once the EVT cells fall below the extinction depth, so the
    # result depends on roundoff in the ILU0 solve changed in #3160; matched
    # without the mf2005/ prefix, which models from a local checkout do not have
    "testevt": "6.8.2",
    # rewetting cells make the result depend on roundoff in the ILU0 solve
    # changed in #3160
    "test028_sfr_rewet": "6.8.2",
    # sensitive to roundoff in the ILUT solve changed in #3146, which is
    # bit-identical with gfortran but differs with ifort in the Windows
    # extended build
    "test016_Keating_disu_250_xt3d": "6.8.2",
    # CHD rate now includes exchange flow, so the CHD budget differs from 6.8.x
    "test001i_gwf-gwf": "6.8.2",
}
# models to force original regression comparison
# (otherwise enabled with --original-regression)
OG_REG = [
    "test006_gwf3_gnc_nr",
    "test006_gwf3_nr",
    "test014_NWTP3High_mfusg",
    "test015_KeatingLike_disu_mfusg",
    "test016_Keating_disu_mfusg",
    "test041_flowdivert_mfusg",
    "test053_npf-a_mfusg",
    "test053_npf-b_mfusg",
]


@cache
def _binary_version(exe: Path) -> Version:
    # "mf6: 6.8.2 10/28/2026"
    out = subprocess.run([exe, "-v"], capture_output=True, text=True).stdout
    return Version(out.split()[1])


def regression_version(targets) -> Version:
    """Version of the regression binary, or 0 when there is none."""
    exe = targets.get("mf6_regression")
    return _binary_version(exe) if exe else Version("0")


def pytest_generate_tests(metafunc):
    # Use the --models-path command line option once or more to specify
    # model directories. If at least one --models_path is provided,
    # external tests (i.e. those using models from an external repo)
    # will run against model input files found in the given location
    # on the local filesystem rather than model input files from the
    # official model registry. This is useful for testing changes to
    # test model input files during MF6 development. See conftest.py
    # for the models_path fixture and CLI argument definitions.
    if "model_name" in metafunc.fixturenames:
        models_paths = metafunc.config.getoption("--models-path")
        models_paths = [
            Path(p).expanduser().resolve().absolute() for p in models_paths or []
        ]
        registry = LocalRegistry() if any(models_paths) else DEFAULT_REGISTRY
        registry_type = type(registry).__name__.lower().replace("registry", "")
        metafunc.parametrize("registry", [registry], ids=[registry_type])
        models = []
        if "local" in registry_type:
            namefile_pattern = (
                metafunc.config.getoption("--namefile-pattern") or "mfsim.nam"
            )
            for path in models_paths:
                registry.index(path, namefile=namefile_pattern)
            models.extend(registry.models.keys())
        else:
            for model_prefix in PREFIXES:
                models.extend(
                    [m for m in registry.models.keys() if m.startswith(model_prefix)]
                )
        models = sorted(models)
        metafunc.parametrize("model_name", models, ids=models)


@pytest.mark.slow
@pytest.mark.external
@pytest.mark.regression
def test_model(
    registry,
    model_name,
    tmp_path,
    markers,
    targets,
    function_tmpdir,
    original_regression,
):
    exclude = any(s in model_name for s in EXCLUDE) or any(
        model_name.endswith(s) and regression_version(targets) <= Version(v)
        for s, v in EXCLUDE_REGRESSION.items()
    )
    devonly = "dev" in model_name and "not developmode" in markers
    large = "large" in model_name and "not large" in markers
    if exclude or devonly or large:
        reason = "excluded" if exclude else "developmode only"
        pytest.skip(f"Skipping: {model_name} ({reason})")

    # TODO: avoid this intermediate copy? it's needed
    # because the simulation workspace should only be
    # a subset of all the model directory contents in
    # some cases. maybe allow filtering in `copy_to`?
    registry.copy_to(tmp_path, model_name)
    if "mfsim.nam" in os.listdir(tmp_path):
        src_workspace = tmp_path
        mf6_workspace = function_tmpdir / "mf6"
    else:
        # mf2005 model, run the mf5to6 converter
        mf6_workspace = function_tmpdir / "mf6"
        src_workspace = function_tmpdir / "mf5to6"
        npth = setup_mf5to6(tmp_path, src_workspace)
        nam = os.path.basename(npth)
        exe = os.path.abspath(targets["mf5to6"])
        print("MODFLOW 5 to 6 converter run for", nam, "using executable", exe)
        success, _ = flopy.run_model(
            exe,
            nam,
            model_ws=src_workspace,
            normal_msg="Program terminated normally",
            cargs="mf6",
        )
        assert success

    copytree(src_workspace, mf6_workspace)
    if (
        comparison := detect_comparison(tmp_path)
        if original_regression or any(s in model_name for s in OG_REG)
        else Comparison.MF6_REGRESSION
    ) == Comparison.MF6_REGRESSION:
        copytree(src_workspace, mf6_workspace / comparison.value)

    test = TestFramework(
        name=model_name,
        workspace=mf6_workspace,
        targets=targets,
        compare=comparison,
        verbose=False,
    )
    test.run()
