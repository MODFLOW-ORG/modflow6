"""
Test IMS input checks.

- keywords that are not IMS input (LINEAR_SOLVER, RED_BLACK_ORDERING)
- an output record without its FILEOUT file name
- a keyword repeated in a block, which is a warning
- the INNER_RCLOSE convergence options, and INNER_RCLOSE without a value
"""

import flopy
import pytest

OPTIONS = "NO_PTC ALL"
NONLINEAR = "OUTER_DVCLOSE 1.0e-9\n  OUTER_MAXIMUM 25"
LINEAR = (
    "INNER_MAXIMUM 30\n  INNER_DVCLOSE 1.0e-9\n  INNER_RCLOSE 1.0e-6 STRICT\n"
    "  LINEAR_ACCELERATION bicgstab"
)

# case: (blocks, message, run succeeds)
cases = {
    "valid": ({}, None, True),
    "rclose-l2norm": (
        {"linear": LINEAR.replace("STRICT", "L2NORM_RCLOSE")},
        None,
        True,
    ),
    "rclose-relative": (
        {"linear": LINEAR.replace("STRICT", "RELATIVE_RCLOSE")},
        None,
        True,
    ),
    "rclose-no-value": (
        {"linear": LINEAR.replace("INNER_RCLOSE 1.0e-6 STRICT", "INNER_RCLOSE")},
        "Could not read variable of type DOUBLE PRECISION",
        False,
    ),
    "linear-solver": (
        {"nonlinear": NONLINEAR + "\n  LINEAR_SOLVER DEFAULT"},
        'Input file tag not found: "LINEAR_SOLVER" in block "NONLINEAR".',
        False,
    ),
    "red-black": (
        {"linear": LINEAR + "\n  RED_BLACK_ORDERING"},
        'Input file tag not found: "RED_BLACK_ORDERING" in block "LINEAR".',
        False,
    ),
    "csv-no-file": (
        {"options": OPTIONS + "\n  CSV_OUTER_OUTPUT"},
        'record that includes keyword "CSV_OUTER_OUTPUT" is not properly formed.',
        False,
    ),
    "repeated": (
        {"nonlinear": NONLINEAR + "\n  OUTER_MAXIMUM 50"},
        'Input tag "OUTER_MAXIMUM" is repeated in block "NONLINEAR" of file '
        '"sim.ims". Remove the repeated entry.',
        True,
    ),
}


# residual convergence option reported in the listing file
rclose_option = {"rclose-l2norm": 2, "rclose-relative": 3}


def ims_text(options=OPTIONS, nonlinear=NONLINEAR, linear=LINEAR):
    return (
        f"BEGIN options\n  {options}\nEND options\n\n"
        f"BEGIN nonlinear\n  {nonlinear}\nEND nonlinear\n\n"
        f"BEGIN linear\n  {linear}\nEND linear\n"
    )


@pytest.mark.parametrize("case", cases)
def test_ims_input(function_tmpdir, targets, case):
    blocks, msg, succeeds = cases[case]
    sim = flopy.mf6.MFSimulation(sim_ws=str(function_tmpdir), exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(sim, filename="sim.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]]
    )
    sim.write_simulation(silent=True)
    (function_tmpdir / ims.filename).write_text(ims_text(**blocks))

    success, buff = sim.run_simulation(silent=True, report=True)
    assert success == succeeds, "\n".join(buff)
    if msg is None:
        lst = (function_tmpdir / "mfsim.lst").read_text()
        assert "PSEUDO-TRANSIENT CONTINUATION DISABLED FOR ALL" in lst
        option = rclose_option.get(case, 1)
        assert f"RESIDUAL CONVERGENCE OPTION           = {option}" in lst
    else:
        assert msg in " ".join(" ".join(buff).split())
