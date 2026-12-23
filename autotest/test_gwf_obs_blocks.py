"""
Test OBS input forms read by the input data model.

A three cell model with constant heads of 1 and 0 at its ends has a head
of 0.5 in the middle cell and a flow of 0.5 between cells. The model OBS
file has an empty CONTINUOUS block and BINARY blocks with comments after
the block header values. The CHD OBS file has only an OPTIONS block. The
"name" case names the model OBS file the same as the NPF package.

Other text after the header values is ignored as in the legacy reader, and
a file name may start with a comment character (test_obs_header_text).
flopy3 doesn't read // or other words after the values, and flopy4 reads a
# file name as a comment.
"""

import flopy
import numpy as np
import pytest

cases = ["blocks", "name"]

MODEL_OBS = """BEGIN options
  DIGITS 10
END options

BEGIN continuous FILEOUT empty.csv
END continuous

BEGIN continuous FILEOUT head.bsv BINARY  # head in the middle cell
  h2 HEAD 1 1 2
END continuous

BEGIN continuous FILEOUT flow.bsv BINARY ! flow between cells
  q12 FLOW-JA-FACE 1 1 1 1 1 2
END continuous
"""

CHD_OBS = """BEGIN options
  PRINT_INPUT
END options
"""


def run_model(ws, targets, model_obs, pname=""):
    """Write and run the model with the given model OBS file text."""
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, inner_dvclose=1e-9, outer_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, ncol=3)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]]
    )
    sim.write_simulation(silent=True)

    # write the OBS files and add them to the model and CHD input
    (ws / "gwf.obs").write_text(model_obs)
    (ws / "chd.obs").write_text(CHD_OBS)
    nam = (ws / "gwf.nam").read_text()
    nam = nam.replace("END packages", f"  OBS6  gwf.obs{pname}\nEND packages")
    (ws / "gwf.nam").write_text(nam)
    chd = (ws / "gwf.chd").read_text()
    chd = chd.replace("END options", "  OBS6  FILEIN  chd.obs\nEND options", 1)
    (ws / "gwf.chd").write_text(chd)

    success, buff = sim.run_simulation(silent=True, report=True)
    assert success, "\n".join(buff)


@pytest.mark.parametrize("case", cases)
def test_obs_blocks(function_tmpdir, targets, case):
    ws = function_tmpdir
    run_model(ws, targets, MODEL_OBS, " npf" if case == "name" else "")
    assert (ws / "empty.csv").is_file()
    head = flopy.utils.Mf6Obs(ws / "head.bsv", isBinary=True).get_data()
    flow = flopy.utils.Mf6Obs(ws / "flow.bsv", isBinary=True).get_data()
    assert np.allclose(head["H2"], 0.5)
    assert np.allclose(np.abs(flow["Q12"]), 0.5)


# CONTINUOUS block header text after FILEOUT, and the output file name
header_text = {
    "slash_comment": ("h.csv // a comment", "h.csv"),
    "words": ("h.csv not a keyword", "h.csv"),
    "hash_name": ("#h.csv", "#h.csv"),
}


@pytest.mark.parametrize("case", header_text)
def test_obs_header_text(function_tmpdir, targets, case):
    ws = function_tmpdir
    text, fname = header_text[case]
    obs = f"BEGIN continuous FILEOUT {text}\n  h2 HEAD 1 1 2\nEND continuous\n"
    run_model(ws, targets, obs)
    head = np.genfromtxt(ws / fname, names=True, delimiter=",")
    assert np.allclose(head["H2"], 0.5)


# model OBS file text and the expected error, or None if the run should
# succeed with a warning
ERROR_CASES = {
    "no_fileout": (
        "BEGIN continuous h.csv\n  h2 HEAD 1 1 2\nEND continuous\n",
        'Expected "FILEOUT" in block header, found "H.CSV".',
    ),
    "no_fname": (
        "BEGIN continuous FILEOUT\n  h2 HEAD 1 1 2\nEND continuous\n",
        'Expected "OBS_OUTPUT_FILE_NAME" in block header.',
    ),
    "unknown_option": (
        "BEGIN options\n  UNKNOWN\nEND options\n",
        'Input file tag not found: "UNKNOWN" in block "OPTIONS".',
    ),
    "repeated_digits": (
        "BEGIN options\n  DIGITS 5\n  DIGITS 12\nEND options\n"
        "BEGIN continuous FILEOUT h.csv\n  h2 HEAD 1 1 2\nEND continuous\n",
        None,
    ),
    "unknown_block": (
        "BEGIN unknown\n  junk\nEND unknown\n"
        "BEGIN continuous FILEOUT h.csv\n  h2 HEAD 1 1 2\nEND continuous\n",
        'Unknown block "UNKNOWN".',
    ),
    "options_after_continuous": (
        "BEGIN continuous FILEOUT h.csv\n  h2 HEAD 1 1 2\nEND continuous\n"
        "BEGIN options\n  DIGITS 5\nEND options\n",
        'Block "OPTIONS" is out of order, repeated, or not expected here.',
    ),
    "unknown_between_continuous": (
        "BEGIN continuous FILEOUT h.csv\n  h2 HEAD 1 1 2\nEND continuous\n"
        "BEGIN unknown\nEND unknown\n"
        "BEGIN continuous FILEOUT q.csv\n  q12 FLOW-JA-FACE 1 1 1 1 1 2\n"
        "END continuous\n",
        'Unknown block "UNKNOWN".',
    ),
}


@pytest.mark.parametrize("case", ERROR_CASES.keys())
def test_obs_input_errors(function_tmpdir, targets, case):
    text, error = ERROR_CASES[case]
    ws = function_tmpdir
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, ncol=3)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]]
    )
    sim.write_simulation(silent=True)
    (ws / "gwf.obs").write_text(text)
    nam = (ws / "gwf.nam").read_text()
    nam = nam.replace("END packages", "  OBS6  gwf.obs\nEND packages")
    (ws / "gwf.nam").write_text(nam)

    success, buff = sim.run_simulation(silent=True, report=True)
    out = " ".join(" ".join(buff).split())
    if error is None:
        assert success, out
        assert "WARNING" in out
        lst = (ws / "gwf.lst").read_text()
        assert "number of digits of precision set to:  5" in lst
    else:
        assert not success
        assert error in out
        assert "gwf.obs" in out
