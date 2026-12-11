"""
Test mover input errors for model and exchange movers.

A package listed more than once in the PACKAGES block is reported as an
input error, and packages with the same name in different models are
accepted. Other invalid mover input is reported with the name of the
mover input file.
"""

import flopy
import pytest
from framework import TestFramework
from test_gwf_exgmvr01 import build_simulation
from test_gwf_mvr01 import get_model

errmsg = "listed more than once in PACKAGES block."


def build_model_mvr(ws):
    sim = get_model(0, ws)
    return sim, sim.get_model().get_package("mvr")


def build_exchange_mvr(ws):
    sim = build_simulation(0, ws, sim_type="split")
    exg = next(iter(sim.exchange_files))
    # add a package with the same name to both models: these are
    # different packages, so the exchange mover must accept both
    packages = [tuple(row) for row in exg.mvr.packages.get_data()]
    for name in ("left", "right"):
        gwf = sim.get_model(name)
        flopy.mf6.ModflowGwfdrn(
            gwf,
            mover=True,
            pname="drn",
            stress_period_data=[[(0, 0, 0), 1.0, 1.0]],
        )
        packages.append((name, "drn"))
    exg.mvr.packages.set_data(packages)
    exg.mvr.maxpackages.set_data(len(packages))
    return sim, exg.mvr


def build_models(test, mover_type, duplicate):
    build = build_model_mvr if mover_type == "model" else build_exchange_mvr
    sim, mvr = build(test.workspace)
    if duplicate:
        # repeat the first package, differing only in case
        packages = [tuple(row) for row in mvr.packages.get_data()]
        packages.append(tuple(v.upper() for v in packages[0]))
        mvr.packages.set_data(packages)
        mvr.maxpackages.set_data(len(packages))
    return sim, None


def check_output(test, duplicate):
    buff = "\n".join(test.buffs[0])
    assert (errmsg in buff) == duplicate


@pytest.mark.parametrize("duplicate", [False, True], ids=["unique", "duplicate"])
@pytest.mark.parametrize("mover_type", ["model", "exchange"], ids=lambda t: f"{t}_mvr")
def test_mvr_duplicate_packages(function_tmpdir, targets, mover_type, duplicate):
    test = TestFramework(
        name=f"{mover_type}-mvr",
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(t, mover_type, duplicate),
        check=lambda t: check_output(t, duplicate),
        compare=None,
        xfail=duplicate,
    )
    test.run()


def set_model_mvr(sim, case):
    mvr = sim.get_model().get_package("mvr")
    if case == "modelnames":
        mvr.modelnames.set_data(True)
    elif case == "maxpackages":
        mvr.maxpackages.set_data(mvr.maxpackages.get_data() + 1)
    elif case in ("unknown_package", "long_name"):
        pname = "uzf-9" if case == "unknown_package" else "uzf-package-name-1"
        packages = [tuple(row) for row in mvr.packages.get_data()]
        packages[-1] = (pname,)
        mvr.packages.set_data(packages)
    else:
        spd = mvr.perioddata.get_data(0).copy()
        if case == "mvrtype":
            spd["mvrtype"][0] = "bogus"
        elif case == "provider_id":
            spd["id1"][0] = 98
        mvr.perioddata.set_data({0: spd})
    return mvr


def set_exchange_mvr(sim, case):
    mvr = next(iter(sim.exchange_files)).mvr
    if case == "no_modelnames":
        mvr.modelnames.set_data(False)
    elif case == "no_mover":
        sim.get_model("right").get_package("sfr").mover.set_data(False)
    elif case in ("wrong_model", "unknown_model"):
        mname = "left" if case == "wrong_model" else "other"
        packages = [tuple(row) for row in mvr.packages.get_data()]
        packages[-1] = (mname, packages[-1][1])
        mvr.packages.set_data(packages)
    elif case.startswith("period_"):
        spd = mvr.perioddata.get_data(0).copy()
        if case == "period_model":
            spd["mname1"][0] = "other"
        elif case == "period_package":
            spd["pname1"][0] = "nopkg"
        elif case == "period_provider_id":
            spd["id1"][0] = 998
        mvr.perioddata.set_data({0: spd})
    return mvr


input_errors = {
    "modelnames": "MODELNAMES cannot be specified unless the mover package "
    "is for an exchange.",
    "maxpackages": "DOES NOT EQUAL MAXPACKAGES",
    "mvrtype": "Invalid mover type: BOGUS",
    "provider_id": "Provider ID < 1 or greater than package size",
    "unknown_package": 'Package "GWF_MVR01/UZF-9" listed in the PACKAGES '
    "block does not exist or does not support the mover.",
    "long_name": 'Input name "UZF-PACKAGE-NAME-1" exceeds maximum allowed '
    "length (16) for PACKAGENAME.",
    "no_modelnames": "MODELNAMES option must be specified because mover "
    "package is for an exchange.",
    "no_mover": 'MODEL AND PACKAGE "RIGHT/SFR_RIGHT" DOES NOT HAVE MOVER',
    "wrong_model": 'Package "LEFT/SFR_RIGHT" listed in the PACKAGES block '
    "does not exist or does not support the mover.",
    "unknown_model": 'lists a model name ("OTHER") in the PACKAGES input '
    "block that is not a member of the exchange.",
    "period_model": "Mover capability not activated in OTHER/SFR_LEFT",
    "period_package": "Mover capability not activated in LEFT/NOPKG",
    "period_provider_id": "Provider ID < 1 or greater than package size",
}

exchange_cases = (
    "no_modelnames",
    "no_mover",
    "wrong_model",
    "unknown_model",
    "period_model",
    "period_package",
    "period_provider_id",
)


def build_input_error(test, case):
    if case in exchange_cases:
        sim = build_simulation(0, test.workspace, sim_type="split")
        mvr = set_exchange_mvr(sim, case)
    else:
        sim = get_model(0, test.workspace)
        mvr = set_model_mvr(sim, case)
    test.mvr_fname = mvr.filename
    return sim, None


def check_input_error(test, case):
    buff = " ".join(" ".join(test.buffs[0]).split())
    assert input_errors[case] in buff
    fmsg = f"ERROR OCCURRED WHILE READING FILE '{test.mvr_fname}'"
    assert fmsg.lower() in buff.lower()


@pytest.mark.parametrize("case", list(input_errors))
def test_mvr_input_errors(function_tmpdir, targets, case):
    test = TestFramework(
        name=f"mvr-{case}",
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_input_error(t, case),
        check=lambda t: check_input_error(t, case),
        compare=None,
        xfail=True,
    )
    test.run()
