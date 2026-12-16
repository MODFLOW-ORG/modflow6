"""
An input file block that the package does not define, or a defined block
out of its place, is an error. It must never be skipped silently, which
would also skip the valid blocks after it.

Each case edits one input file of a small GWF-GWT simulation and runs it.
If the run succeeds, its results must match the unedited run, so no input
was lost; the run must then fail with an error that names the block.

Not an error: comments and blank lines after the last block, repeated
SOLUTIONGROUP blocks, a block in a file that has no blocks to read (the
GWF-GWT exchange file), and DISU VERTICES and CELL2D blocks without NVERT,
which are not read.
"""

import re

import flopy
import numpy as np
import pytest

UNKNOWN = "BEGIN fooblock\n  x 1\nEND fooblock\n"


def build(ws, exe):
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=exe)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="flow")
    ims = flopy.mf6.ModflowIms(
        sim, outer_maximum=17, inner_maximum=23, filename="flow.ims"
    )
    sim.register_ims_package(ims, ["flow"])
    flopy.mf6.ModflowGwfdis(gwf, ncol=10, nogrb=True)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 9), 0.0]]
    )
    gwt = flopy.mf6.ModflowGwt(sim, modelname="trans")
    imst = flopy.mf6.ModflowIms(
        sim, linear_acceleration="BICGSTAB", filename="trans.ims"
    )
    sim.register_ims_package(imst, ["trans"])
    flopy.mf6.ModflowGwtdis(gwt, ncol=10, nogrb=True)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=True, alh=1.0, ath1=1.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(0, 0, 0), 1.0]])
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="trans.ucn",
        saverecord=[("CONCENTRATION", "LAST")],
    )
    flopy.mf6.ModflowGwfgwt(
        sim, exgtype="GWF6-GWT6", exgmnamea="flow", exgmnameb="trans"
    )
    sim.write_simulation(silent=True)
    return sim


def block(text, name):
    """The text of the first block with this name, BEGIN to END line."""
    m = re.search(rf"^BEGIN {name}\b.*?^END {name}[^\n]*\n", text, re.I | re.M | re.S)
    assert m, f"no {name} block"
    return m.group(0)


def insert_before(name, new):
    def edit(text):
        b = block(text, name)
        return text.replace(b, new + b, 1)

    return edit


def rename(name, new):
    def edit(text):
        b = block(text, name)
        renamed = re.sub(rf"^(BEGIN|END) {name}\b", rf"\1 {new}", b, flags=re.I | re.M)
        return text.replace(b, renamed, 1)

    return edit


def move_after(name, after):
    def edit(text):
        b = block(text, name)
        text = text.replace(b, "", 1)
        a = block(text, after)
        return text.replace(a, a + b, 1)

    return edit


def repeat_empty_first(name):
    """An empty block with this name first; the original is then a repeat."""

    def edit(text):
        b = block(text, name)
        return text.replace(b, f"BEGIN {name}\nEND {name}\n" + b, 1)

    return edit


def split_solution_group(text):
    """Put the transport solution in a second SOLUTIONGROUP block."""
    return re.sub(
        r"^(\s*ims6\s+trans\.ims\s+trans\s*\n)",
        r"END solutiongroup 1\nBEGIN solutiongroup 2\n\1",
        text,
        count=1,
        flags=re.I | re.M,
    ).replace("END solutiongroup  1", "END solutiongroup 2")


def append(new):
    def edit(text):
        return text + new

    return edit


# input file, edit, and text the error must give, or None if the edit is
# not an error
CASES = {
    "ims_unknown": ("flow.ims", insert_before("nonlinear", UNKNOWN), '"FOOBLOCK"'),
    "ims_misspelled": ("flow.ims", rename("nonlinear", "nonlinea"), '"NONLINEA"'),
    "dsp_unknown": ("trans.dsp", insert_before("griddata", UNKNOWN), '"FOOBLOCK"'),
    "dsp_misspelled": ("trans.dsp", rename("griddata", "griddta"), '"GRIDDTA"'),
    "dsp_out_of_order": ("trans.dsp", move_after("options", "griddata"), '"OPTIONS"'),
    "dsp_repeated": ("trans.dsp", repeat_empty_first("options"), '"OPTIONS"'),
    "dsp_trailing": ("trans.dsp", append(UNKNOWN), '"FOOBLOCK"'),
    "nam_trailing": ("flow.nam", append(UNKNOWN), '"FOOBLOCK"'),
    "chd_before_period": ("flow.chd", insert_before("period", UNKNOWN), "FOOBLOCK"),
    "dsp_trailing_comment": ("trans.dsp", append("\n# a comment\n\n"), None),
    "simnam_two_groups": ("mfsim.nam", split_solution_group, None),
    "exg_placeholder": ("sim.gwfgwt", append("BEGIN options\nEND options\n"), None),
}


def run(sim):
    success, buff = sim.run_simulation(silent=True, report=True)
    return success, " ".join(" ".join(buff).split())


def evidence(ws):
    """Results that depend on every block of the edited files."""
    conc = flopy.utils.HeadFile(ws / "trans.ucn", text="CONCENTRATION").get_data()
    sim_lst = (ws / "mfsim.lst").read_text()
    trans_lst = (ws / "trans.lst").read_text()
    return conc, {
        "IMS NONLINEAR read": "(MXITER) = 17" in sim_lst,
        "DSP GRIDDATA read": "ALH set from input file" in trans_lst,
        "DSP OPTIONS read": "XT3D formulation [0=INACTIVE, 1=ACTIVE, 3=ACTIVE RHS] "
        "set to: 0" in trans_lst,
    }


@pytest.mark.parametrize("case", CASES.keys())
def test_unknown_blocks(function_tmpdir, targets, case):
    fname, edit, error = CASES[case]
    exe = targets["mf6"]

    base_ws = function_tmpdir / "base"
    success, out = run(build(base_ws, exe))
    assert success, out
    base_conc, base_flags = evidence(base_ws)
    assert all(base_flags.values()), base_flags

    ws = function_tmpdir / "edited"
    sim = build(ws, exe)
    f = ws / fname
    f.write_text(edit(f.read_text()))
    success, out = run(sim)

    if success:
        # nothing may be lost: the edited run reads all the input
        conc, flags = evidence(ws)
        lost = [k for k, v in flags.items() if not v]
        assert not lost, f"input not read: {lost}"
        assert np.allclose(conc, base_conc), "input not read: results differ"

    if error is None:
        assert success, out
    else:
        assert not success, f"no error for {error} in {fname}"
        assert error in out.upper(), out
        assert fname in out, out


@pytest.mark.parametrize("stray", [False, True])
def test_disu_vertices_without_nvert(function_tmpdir, targets, stray):
    """DISU VERTICES and CELL2D blocks are not read without NVERT; a block
    after them is still checked."""
    from flopy.utils.gridutil import get_disu_kwargs

    ws = function_tmpdir
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    disu = get_disu_kwargs(
        1, 1, 3, np.ones(3), np.ones(1), 1.0, np.zeros(1), return_vertices=True
    )
    flopy.mf6.ModflowGwfdisu(gwf, nogrb=True, **disu)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0,), 1.0], [(2,), 0.0]])
    sim.write_simulation(silent=True)

    f = ws / "m.disu"
    lines = [ln for ln in f.read_text().splitlines() if "NVERT" not in ln.upper()]
    text = "\n".join(lines) + "\n"
    assert re.search(r"^BEGIN vertices", text, re.I | re.M)
    if stray:
        text += UNKNOWN
    f.write_text(text)

    success, out = run(sim)
    if stray:
        assert not success, "no error for a block after CELL2D"
        assert '"FOOBLOCK"' in out.upper(), out
    else:
        assert success, out
