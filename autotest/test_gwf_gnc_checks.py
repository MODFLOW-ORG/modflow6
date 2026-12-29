"""
Test ghost-node correction (GNC) input checks and loading for a model and
for GWF-GWF exchanges.

- implicit GNC with a symmetric (CG) linear solver is an error
- a GNC cell outside the active domain is an error
- a GNC cellid outside the grid is an error; an all zero contributing
  cellid is no contributing cell
- a GNC file ending without END GNCDATA is an error
- the PRINT_INPUT, PRINT_FLOWS and EXPLICIT options of a model GNC
- an exchange GNC error names the GNC input file
- an exchange GNC with fewer or more GNCDATA rows than NUMGNC is an error
- two exchanges can each have a GNC, and each changes the heads
- a model named like an exchange can have its own GNC
- an exchange can have only one GNC file
- an exchange can have both a GNC and an OBS file
"""

import flopy
import numpy as np
import pytest

GNC_OPTIONS = {"implicit": "", "explicit": "BEGIN options\n  EXPLICIT\nEND options\n"}


def gnc_text(rows, options="", numgnc=None, end=True):
    """GNC input file text, one GNCDATA row per string. NUMGNC is the
    number of rows unless given, and end=False leaves out END GNCDATA."""
    numgnc = len(rows) if numgnc is None else numgnc
    return (
        options
        + f"BEGIN dimensions\n  NUMGNC {numgnc}\n  NUMALPHAJ 1\nEND dimensions\n"
        + "BEGIN gncdata\n"
        + "".join(f"  {row}\n" for row in rows)
        + ("END gncdata\n" if end else "")
    )


def add_gwf(sim, name, ncol, chd, idomain=None, newton=False):
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, newtonoptions="NEWTON" if newton else None
    )
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=ncol, idomain=idomain)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        saverecord=[("HEAD", "ALL")],
        printrecord=[("BUDGET", "ALL")],
    )
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    return gwf


def add_model_gnc(ws, name, text):
    """Add a GNC file to a written model's name file."""
    nam = ws / f"{name}.nam"
    nam.write_text(
        nam.read_text().replace(
            "END packages", f"  GNC6  {name}.gnc  gnc\nEND packages"
        )
    )
    (ws / f"{name}.gnc").write_text(text)


def add_exchange_gnc(ws, exgfile, gncfile, text):
    """Add a GNC file to a written exchange's options."""
    exg = ws / exgfile
    exg.write_text(
        exg.read_text().replace(
            "BEGIN options", f"BEGIN options\n  GNC6  FILEIN  {gncfile}", 1
        )
    )
    (ws / gncfile).write_text(text)


def run(sim):
    success, buff = sim.run_simulation(silent=True, report=True)
    return success, " ".join(" ".join(buff).split())


@pytest.mark.parametrize("acceleration", ["CG", "BICGSTAB"])
def test_gnc_implicit_symmetric_solver(function_tmpdir, targets, acceleration):
    sim = flopy.mf6.MFSimulation(sim_ws=function_tmpdir, exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, linear_acceleration=acceleration)
    add_gwf(sim, "gwf", 3, [[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]])
    sim.write_simulation(silent=True)
    add_model_gnc(function_tmpdir, "gwf", gnc_text(["1 1 1  1 1 2  1 1 3  0.25"]))
    success, buff = run(sim)
    if acceleration == "CG":
        assert not success
        assert "PRODUCES AN ASYMMETRIC COEFFICIENT MATRIX" in buff
    else:
        assert success, buff


def test_gnc_inactive_cell(function_tmpdir, targets):
    sim = flopy.mf6.MFSimulation(sim_ws=function_tmpdir, exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    idomain = np.array([0, 1, 1, 1]).reshape((1, 1, 4))
    add_gwf(sim, "gwf", 4, [[(0, 0, 1), 1.0], [(0, 0, 3), 0.0]], idomain=idomain)
    sim.write_simulation(silent=True)
    add_model_gnc(function_tmpdir, "gwf", gnc_text(["1 1 1  1 1 2  1 1 3  0.25"]))
    success, buff = run(sim)
    assert not success
    assert "GWF Cell is outside active grid domain: (1,1,1)" in buff
    assert "ERROR OCCURRED WHILE READING FILE 'gwf.gnc'" in buff


# GNCDATA row and the expected error, or None if the run should succeed
CELLID_CASES = {
    "valid": ("1 1 1  1 1 2  1 1 3  0.25", None),
    "j-zero": ("1 1 1  1 1 2  0 0 0  0.0", None),
    "j-column": (
        "1 1 1  1 1 2  1 1 4  0.25",
        "GWF cellid (1,1,4) is outside of the grid.",
    ),
    "j-partial-zero": (
        "1 1 1  1 1 2  1 1 0  0.25",
        "GWF cellid (1,1,0) is outside of the grid.",
    ),
    "n-row": (
        "1 2 1  1 1 2  1 1 3  0.25",
        "GWF cellid (1,2,1) is outside of the grid.",
    ),
    "m-layer": (
        "1 1 1  2 1 2  1 1 3  0.25",
        "GWF cellid (2,1,2) is outside of the grid.",
    ),
}


@pytest.mark.parametrize("case", CELLID_CASES)
def test_gnc_cellid(function_tmpdir, targets, case):
    row, errmsg = CELLID_CASES[case]
    sim = flopy.mf6.MFSimulation(sim_ws=function_tmpdir, exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    add_gwf(sim, "gwf", 3, [[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]])
    sim.write_simulation(silent=True)
    add_model_gnc(function_tmpdir, "gwf", gnc_text([row]))
    success, buff = run(sim)
    if errmsg is None:
        assert success, buff
    else:
        assert not success
        assert errmsg in buff
        assert "ERROR OCCURRED WHILE READING FILE 'gwf.gnc'" in buff


def test_gnc_missing_end(function_tmpdir, targets):
    sim = flopy.mf6.MFSimulation(sim_ws=function_tmpdir, exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    add_gwf(sim, "gwf", 3, [[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]])
    sim.write_simulation(silent=True)
    add_model_gnc(
        function_tmpdir, "gwf", gnc_text(["1 1 1  1 1 2  1 1 3  0.25"], end=False)
    )
    success, buff = run(sim)
    assert not success
    assert "Unexpected end of file reached." in buff
    assert "gwf.gnc" in buff


def model_gnc_heads(ws, exe, options):
    """Heads of a 3-cell model with one GNC, and its list file text."""
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=exe)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(
        sim,
        linear_acceleration="BICGSTAB",
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
    )
    gwf = add_gwf(sim, "gwf", 3, [[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]])
    sim.write_simulation(silent=True)
    add_model_gnc(ws, "gwf", gnc_text(["1 1 2  1 1 3  1 1 1  0.25"], options))
    success, buff = run(sim)
    assert success, buff
    head = gwf.output.head().get_data().ravel()
    return head, (ws / "gwf.lst").read_text()


def test_gnc_model_options(function_tmpdir, targets):
    exe = targets["mf6"]
    head, lst = model_gnc_heads(function_tmpdir / "implicit", exe, "")
    assert "THE LIST OF GHOST-NODE CORRECTIONS WILL BE PRINTED." not in lst
    assert "GHOST NODE CORRECTION RESULTS" not in lst

    options = "BEGIN options\n  PRINT_INPUT\n  PRINT_FLOWS\nEND options\n"
    head_print, lst = model_gnc_heads(function_tmpdir / "print", exe, options)
    assert "THE LIST OF GHOST-NODE CORRECTIONS WILL BE PRINTED." in lst
    assert "DELTAQGNC VALUES WILL BE PRINTED TO THE LIST FILE." in lst
    assert "GHOST NODE CORRECTION RESULTS" in lst
    assert np.allclose(head_print, head)

    head_explicit, lst = model_gnc_heads(
        function_tmpdir / "explicit", exe, GNC_OPTIONS["explicit"]
    )
    assert "GHOST NODE CORRECTION IS EXPLICIT." in lst
    # explicit GNC lags an outer iteration, so it converges to the same heads
    assert np.allclose(head_explicit, head, atol=1e-6)


def build_exchange_sim(ws, exe, names, ncol=2, newton=False):
    """Models of ncol cells in a row, each joined to the next by an exchange."""
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=exe)
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB")
    nmodels = len(names)
    for i, name in enumerate(names):
        chd = []
        if i == 0:
            chd = [[(0, 0, 0), 1.0]]
        elif i == nmodels - 1:
            chd = [[(0, 0, ncol - 1), 0.0]]
        add_gwf(sim, name, ncol, chd, newton=newton)
    sim.register_ims_package(ims, names)
    exgfiles = []
    for i in range(nmodels - 1):
        exgfile = f"ex{i + 1}.gwfgwf"
        flopy.mf6.ModflowGwfgwf(
            sim,
            exgtype="GWF6-GWF6",
            exgmnamea=names[i],
            exgmnameb=names[i + 1],
            nexg=1,
            newton=newton,
            exchangedata=[[(0, 0, ncol - 1), (0, 0, 0), 1, 0.5, 0.5, 1.0]],
            filename=exgfile,
        )
        exgfiles.append(exgfile)
    sim.write_simulation(silent=True)
    return sim, exgfiles


def test_gnc_exchange_error_names_file(function_tmpdir, targets):
    sim, exgfiles = build_exchange_sim(
        function_tmpdir, targets["mf6"], ["m1", "m2"], newton=True
    )
    add_exchange_gnc(
        function_tmpdir,
        exgfiles[0],
        "ex1.gnc",
        gnc_text(["1 1 2  1 1 1  1 1 1  0.0"], GNC_OPTIONS["explicit"]),
    )
    success, buff = run(sim)
    assert not success
    assert "GNC is explicit, but GWF exchange has active newton." in buff
    assert "ERROR OCCURRED WHILE READING FILE 'ex1.gnc'" in buff


EXG_ROW = "1 1 2  1 1 1  1 1 1  0.25"
# NUMGNC, GNCDATA rows, and the expected error
EXG_ROW_COUNT_CASES = {
    "too-few": (2, [EXG_ROW], "GNCDATA block has 1 rows, but NUMGNC is 2."),
    "too-many": (
        1,
        [EXG_ROW, EXG_ROW],
        "line count exceeds input dimension. Expected rows=1.",
    ),
}


@pytest.mark.parametrize("case", EXG_ROW_COUNT_CASES)
def test_gnc_exchange_row_count(function_tmpdir, targets, case):
    numgnc, rows, errmsg = EXG_ROW_COUNT_CASES[case]
    sim, exgfiles = build_exchange_sim(function_tmpdir, targets["mf6"], ["m1", "m2"])
    add_exchange_gnc(
        function_tmpdir, exgfiles[0], "ex1.gnc", gnc_text(rows, numgnc=numgnc)
    )
    success, buff = run(sim)
    assert not success
    assert errmsg in buff
    assert "ex1.gnc" in buff


def test_gnc_two_exchanges(function_tmpdir, targets):
    names = ["m1", "m2", "m3"]
    heads = {}
    for case in ("gnc", "nognc"):
        ws = function_tmpdir / case
        sim, exgfiles = build_exchange_sim(ws, targets["mf6"], names)
        if case == "gnc":
            for i, exgfile in enumerate(exgfiles):
                add_exchange_gnc(
                    ws,
                    exgfile,
                    f"ex{i + 1}.gnc",
                    gnc_text(["1 1 2  1 1 1  1 1 1  0.25"]),
                )
        success, buff = run(sim)
        assert success, buff
        heads[case] = np.concatenate(
            [
                flopy.utils.HeadFile(ws / f"{name}.hds").get_data().ravel()
                for name in names
            ]
        )
    # each exchange loaded its own GNC file, and the corrections changed the heads
    lst = (function_tmpdir / "gnc" / "mfsim.lst").read_text()
    assert "ex1.gnc" in lst
    assert "ex2.gnc" in lst
    assert not np.allclose(heads["gnc"], heads["nognc"])


def test_gnc_model_named_like_exchange(function_tmpdir, targets):
    # a model named like the first exchange (GWFGWF_1) must not share input
    # memory with that exchange's GNC
    names = ["gwfgwf_1", "m2"]
    sim, exgfiles = build_exchange_sim(function_tmpdir, targets["mf6"], names, ncol=3)
    add_model_gnc(function_tmpdir, names[0], gnc_text(["1 1 1  1 1 2  1 1 3  0.25"]))
    add_exchange_gnc(
        function_tmpdir, exgfiles[0], "ex1.gnc", gnc_text(["1 1 3  1 1 1  1 1 2  0.25"])
    )
    success, buff = run(sim)
    assert success, buff


def test_gnc_exchange_obs(function_tmpdir, targets):
    # the exchange flow observation, positive into the first model, matches
    # the flow between that model's cells, which have a conductance of one,
    # with and without GNC
    names = ["m1", "m2"]
    flows = {}
    for case in ("gnc", "nognc"):
        ws = function_tmpdir / case
        sim, exgfiles = build_exchange_sim(ws, targets["mf6"], names)
        exg = ws / exgfiles[0]
        exg.write_text(
            exg.read_text().replace(
                "BEGIN options", "BEGIN options\n  OBS6  FILEIN  ex1.obs", 1
            )
        )
        (ws / "ex1.obs").write_text(
            "BEGIN continuous FILEOUT ex1.obs.bsv BINARY\n"
            "  q1 FLOW-JA-FACE 1\n"
            "END continuous\n"
        )
        if case == "gnc":
            add_exchange_gnc(
                ws, exgfiles[0], "ex1.gnc", gnc_text(["1 1 2  1 1 1  1 1 1  0.25"])
            )
        success, buff = run(sim)
        assert success, buff
        head = flopy.utils.HeadFile(ws / "m1.hds").get_data().ravel()
        obs = flopy.utils.Mf6Obs(ws / "ex1.obs.bsv", isBinary=True).get_data()
        flows[case] = obs["Q1"][-1]
        assert np.isclose(flows[case], head[1] - head[0], atol=1e-6)
    assert not np.isclose(flows["gnc"], flows["nognc"])


def test_gnc_exchange_duplicate_filein(function_tmpdir, targets):
    sim, exgfiles = build_exchange_sim(function_tmpdir, targets["mf6"], ["m1", "m2"])
    for gncfile in ("ex1a.gnc", "ex1b.gnc"):
        add_exchange_gnc(
            function_tmpdir,
            exgfiles[0],
            gncfile,
            gnc_text(["1 1 2  1 1 1  1 1 1  0.25"]),
        )
    success, buff = run(sim)
    assert not success
    assert 'Multiple FILEIN keywords detected for tag "GNC6_FILENAME"' in buff
    assert f"ERROR OCCURRED WHILE READING FILE '{exgfiles[0]}'" in buff
