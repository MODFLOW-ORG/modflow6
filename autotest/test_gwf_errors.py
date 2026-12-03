"""
Test to make sure that mf6 is failing with the correct error messages.  This
test script is set up to be extensible so that simple models can be created
very easily and tested with different options to succeed or fail correctly.
"""

import subprocess

import flopy
import numpy as np
import pytest
from flopy.utils.gridutil import get_disu_kwargs, get_disv_kwargs
from framework import DNODATA


def run_mf6(argv, ws):
    buff = []
    proc = subprocess.Popen(
        argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=ws
    )
    result, error = proc.communicate()
    if result is not None:
        c = result.decode("utf-8")
        c = c.rstrip("\r\n")
        print(f"{c}")
        buff.append(c)

    return proc.returncode, buff


def run_mf6_error(ws, exe, err_str_list):
    returncode, buff = run_mf6([exe], ws)
    msg = "mf terminated with error"
    if returncode != 0:
        if not isinstance(err_str_list, list):
            err_str_list = [err_str_list]
        for err_str in err_str_list:
            err = any(err_str in s for s in buff)
            if err:
                raise RuntimeError(msg)
            else:
                msg += " but did not print correct error message."
                msg += f'  Correct message should have been "{err_str}"'
                raise ValueError(msg)


def get_minimal_gwf_simulation(
    ws,
    exe,
    name="test",
    simkwargs=None,
    simnamefilekwargs=None,
    tdiskwargs=None,
    gwfkwargs=None,
    imskwargs=None,
    diskwargs=None,
    disukwargs=None,
    disvkwargs=None,
    ickwargs=None,
    npfkwargs=None,
    chdkwargs=None,
):
    if simkwargs is None:
        simkwargs = {}
    if tdiskwargs is None:
        tdiskwargs = {}
    if gwfkwargs is None:
        gwfkwargs = {}
        gwfkwargs["modelname"] = name
    if imskwargs is None:
        imskwargs = {"print_option": "SUMMARY"}
    if diskwargs is None and disukwargs is None and disvkwargs is None:
        diskwargs = {}
        diskwargs["nlay"] = 5
        diskwargs["nrow"] = 5
        diskwargs["ncol"] = 5
        diskwargs["top"] = 0
        diskwargs["botm"] = [-1, -2, -3, -4, -5]
    if ickwargs is None:
        ickwargs = {}
    if npfkwargs is None:
        npfkwargs = {}
    if chdkwargs is None:
        chdkwargs = {}
        nl = diskwargs["nlay"]
        nr = diskwargs["nrow"]
        nc = diskwargs["ncol"]
        chdkwargs["stress_period_data"] = {
            0: [[(0, 0, 0), 0], [(0, nr - 1, nc - 1), 1]]
        }
    sim = flopy.mf6.MFSimulation(
        sim_name=name, version="mf6", exe_name=exe, sim_ws=ws, **simkwargs
    )
    if simnamefilekwargs is not None:
        for k in simnamefilekwargs:
            sim.name_file.__setattr__(k, simnamefilekwargs[k])
    tdis = flopy.mf6.ModflowTdis(sim, **tdiskwargs)
    gwf = flopy.mf6.ModflowGwf(sim, **gwfkwargs)
    ims = flopy.mf6.ModflowIms(sim, **imskwargs)
    if diskwargs is not None:
        dis = flopy.mf6.ModflowGwfdis(gwf, **diskwargs)
    elif disukwargs is not None:
        disu = flopy.mf6.ModflowGwfdisu(gwf, **disukwargs)
    elif disvkwargs is not None:
        disv = flopy.mf6.ModflowGwfdisv(gwf, **disvkwargs)
    ic = flopy.mf6.ModflowGwfic(gwf, **ickwargs)
    npf = flopy.mf6.ModflowGwfnpf(gwf, **npfkwargs)
    if "readarraygrid" in chdkwargs:
        chd = flopy.mf6.modflow.mfgwfchdg.ModflowGwfchdg(gwf, **chdkwargs)
    else:
        chd = flopy.mf6.modflow.mfgwfchd.ModflowGwfchd(gwf, **chdkwargs)
    return sim


def test_simple_model_success(function_tmpdir, targets):
    mf6 = targets["mf6"]

    # test a simple model to make sure it runs and terminates correctly
    sim = get_minimal_gwf_simulation(str(function_tmpdir), mf6)
    sim.write_simulation()
    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode == 0, "mf6 failed for simple model."

    final_message = "Normal termination of simulation."
    failure_message = f'mf6 did not terminate with "{final_message}"'
    assert final_message in buff[-1], failure_message


def test_input_bound(function_tmpdir, targets):
    mf6 = targets["mf6"]

    # test a simple model to make sure it runs and terminates correctly
    sim = get_minimal_gwf_simulation(str(function_tmpdir), mf6)
    sim.write_simulation()

    # update chd to underspecify maxbound
    with open(function_tmpdir / "test.chd", "w") as f:
        f.write("BEGIN options\n")
        f.write("END options\n\n")
        f.write("BEGIN dimensions\n")
        f.write("  MAXBOUND  1\n")
        f.write("END dimensions\n\n")
        f.write("BEGIN period  1\n")
        f.write("  1 1 1 0\n")
        f.write("  1 5 5 1\n")
        f.write("END period  1\n")

    with pytest.raises(RuntimeError):
        # make sure error is set when input dimension is too small
        err_str = "Input error: line count exceeds input dimension. Expected rows=1."
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def test_empty_folder(function_tmpdir, targets):
    mf6 = targets["mf6"]
    with pytest.raises(RuntimeError):
        # make sure mf6 fails when there is no simulation name file
        err_str = "mfsim.nam is not present in working directory."
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def test_sim_errors(function_tmpdir, targets):
    mf6 = targets["mf6"]

    with pytest.raises(RuntimeError):
        # verify that the correct number of errors are reported
        chdkwargs = {}
        chdkwargs["stress_period_data"] = {0: [[(0, 0, 0), 0.0] for i in range(10)]}
        sim = get_minimal_gwf_simulation(
            str(function_tmpdir), exe=mf6, chdkwargs=chdkwargs
        )
        sim.write_simulation()
        err_str = ["1. Cell is already a constant head ((1,1,1))."]
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def test_sim_errors_grid(function_tmpdir, targets):
    mf6 = targets["mf6"]

    with pytest.raises(RuntimeError):
        # verify that the correct number of errors are reported
        chdkwargs = {}
        head = np.full((5, 5, 5), DNODATA, dtype=float)
        for i in range(5):
            head[0, i, 0] = 2.0
        chdkwargs["readarraygrid"] = True
        chdkwargs["head"] = head
        sim = get_minimal_gwf_simulation(
            str(function_tmpdir), exe=mf6, chdkwargs=chdkwargs
        )
        test_model = sim.get_model("test")
        chd2 = flopy.mf6.modflow.mfgwfchdg.ModflowGwfchdg(test_model, **chdkwargs)
        sim.write_simulation()
        err_str = ["1. Cell is already a constant head ((1,1,1))."]
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def test_sim_maxerrors(function_tmpdir, targets):
    mf6 = targets["mf6"]

    with pytest.raises(RuntimeError):
        # verify that the maxerrors keyword gives the correct error output
        simnamefilekwargs = {}
        simnamefilekwargs["maxerrors"] = 5
        chdkwargs = {}
        chdkwargs["stress_period_data"] = {0: [[(0, 0, 0), 0.0] for i in range(10)]}
        sim = get_minimal_gwf_simulation(
            str(function_tmpdir),
            exe=mf6,
            simnamefilekwargs=simnamefilekwargs,
            chdkwargs=chdkwargs,
        )
        sim.write_simulation()
        err_str = [
            "5. Cell is already a constant head ((1,1,1)).",
            "5 additional errors detected but not printed.",
            "UNIT ERROR REPORT:",
            "1. ERROR OCCURRED WHILE READING FILE 'test.chd'",
        ]
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def test_disu_errors(function_tmpdir, targets):
    mf6 = targets["mf6"]

    with pytest.raises(RuntimeError):
        disukwargs = get_disu_kwargs(3, 3, 3, np.ones(3), np.ones(3), 0, [-1, -2, -3])
        top = disukwargs["top"]
        bot = disukwargs["bot"]
        top[9] = 2.0
        bot[9] = 1.0
        sim = get_minimal_gwf_simulation(
            str(function_tmpdir),
            exe=mf6,
            disukwargs=disukwargs,
            chdkwargs={"stress_period_data": [[]]},
        )
        sim.write_simulation()
        err_str = [
            "1. Top elevation (    2.00000    ) for cell 10 is above bottom elevation (",  # noqa
            "-1.00000    ) for cell 1. Based on node numbering rules cell 10 must be",
            "below cell 1.",
            "UNIT ERROR REPORT:1. ERROR OCCURRED WHILE READING FILE './test.disu'",
        ]
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def run_mf6_normalized(ws, exe):
    """Run mf6 and return (returncode, whitespace-normalized stdout)."""
    returncode, buff = run_mf6([exe], ws)
    return returncode, " ".join(" ".join(buff).split())


@pytest.mark.parametrize("idomain_value", [0, -1])
@pytest.mark.parametrize("dis_type", ["dis", "disv"])
def test_dis_excluded_thickness_error(
    function_tmpdir, targets, dis_type, idomain_value
):
    """A cell left with a nonpositive thickness beneath an excluded cell
    reports a single, self-explanatory THICKNESS <= 0 error that names the
    overlying cell and points at its IDOMAIN status."""
    mf6 = targets["mf6"]

    nlay, nrow, ncol = 4, 1, 3
    top = 40.0
    botm = np.empty((nlay, nrow, ncol))
    botm[0] = 30.0
    botm[1] = 20.0
    botm[2] = 10.0
    botm[2, 0, 1] = 4.0  # stale BOTM on the excluded cell, below layer 4
    botm[3] = 5.0
    idomain = np.ones((nlay, nrow, ncol), dtype=int)
    idomain[2, 0, 1] = idomain_value  # excluded cell at layer 3, column 2

    if dis_type == "dis":
        kwargs = {
            "diskwargs": {
                "nlay": nlay,
                "nrow": nrow,
                "ncol": ncol,
                "top": top,
                "botm": botm,
                "idomain": idomain,
            }
        }
        cell, cell_above = "(4,1,2)", "(3,1,2)"
        others = ["(4,1,1)", "(4,1,3)"]
    else:
        disvkwargs = get_disv_kwargs(nlay, nrow, ncol, 1.0, 1.0, top, botm)
        disvkwargs["idomain"] = idomain.reshape(nlay, nrow * ncol)
        kwargs = {
            "disvkwargs": disvkwargs,
            "chdkwargs": {"stress_period_data": {0: [[(0, 0), 35.0]]}},
        }
        cell, cell_above = "(4,2)", "(3,2)"
        others = ["(4,1)", "(4,3)"]

    sim = get_minimal_gwf_simulation(str(function_tmpdir), exe=mf6, **kwargs)
    sim.write_simulation()

    returncode, output = run_mf6_normalized(str(function_tmpdir), mf6)
    assert returncode != 0, "mf6 should have failed on a nonpositive thickness"

    # only the pass-through column fails ...
    assert f"CELL {cell} THICKNESS <= 0." in output
    for other in others:
        assert f"CELL {other}" not in output
    # ... and the explanation is folded into that one numbered item
    assert "2. CELL (" not in output
    assert (
        "The top of this cell is the bottom elevation specified for the "
        f"cell directly above it, cell {cell_above}." in output
    )
    assert "That cell is excluded (IDOMAIN <= 0)" in output
    assert f"ERROR OCCURRED WHILE READING FILE 'test.{dis_type}'" in output


def test_dis_thickness_error_below_active_cell(function_tmpdir, targets):
    """An ordinary nonpositive thickness between two active cells names the
    overlying cell without the excluded-cell note."""
    mf6 = targets["mf6"]

    diskwargs = {
        "nlay": 3,
        "nrow": 1,
        "ncol": 1,
        "top": 10.0,
        "botm": [5.0, 2.0, 4.0],  # layer 3 bottom sits above layer 2 bottom
    }
    chdkwargs = {"stress_period_data": {0: [[(0, 0, 0), 5.0]]}}
    sim = get_minimal_gwf_simulation(
        str(function_tmpdir), exe=mf6, diskwargs=diskwargs, chdkwargs=chdkwargs
    )
    sim.write_simulation()

    returncode, output = run_mf6_normalized(str(function_tmpdir), mf6)
    assert returncode != 0, "mf6 should have failed on a nonpositive thickness"

    assert "CELL (3,1,1) THICKNESS <= 0." in output
    assert (
        "The top of this cell is the bottom elevation specified for the "
        "cell directly above it, cell (2,1,1)." in output
    )
    assert "excluded" not in output


def test_drn_options_error_file(function_tmpdir, targets):
    """Errors in DRN options are reported for the DRN input file."""
    mf6 = targets["mf6"]

    sim = get_minimal_gwf_simulation(str(function_tmpdir), exe=mf6)
    gwf = sim.get_model("test")
    flopy.mf6.ModflowGwfdrn(
        gwf,
        auxiliary=["depth"],
        auxdepthname="not_an_aux",
        stress_period_data={0: [[(0, 1, 1), 0.0, 1.0, 0.0]]},
    )
    # sourced after DRN; its file name was reported before the fix
    flopy.mf6.ModflowGwfghb(
        gwf,
        stress_period_data={0: [[(0, 2, 2), 0.0, 1.0]]},
    )
    sim.write_simulation()

    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode != 0, "mf6 should have failed on an unknown AUXDEPTHNAME"

    output = "\n".join(buff)
    assert "AUXDEPTHNAME was specified as" in output
    assert "ERROR OCCURRED WHILE READING FILE 'test.drn'" in output
    assert "test.ghb" not in output


def test_wel_options_error_file(function_tmpdir, targets):
    """Errors in WEL options are reported for the WEL input file."""
    mf6 = targets["mf6"]

    sim = get_minimal_gwf_simulation(str(function_tmpdir), exe=mf6)
    gwf = sim.get_model("test")
    flopy.mf6.ModflowGwfwel(
        gwf,
        auxiliary=["afrlen"],
        auto_flow_reduce=0.1,
        stress_period_data={0: [[(0, 1, 1), -1.0, 0.5]]},
    )
    # sourced after WEL; its file name was reported before the fix
    flopy.mf6.ModflowGwfghb(
        gwf,
        stress_period_data={0: [[(0, 2, 2), 0.0, 1.0]]},
    )
    sim.write_simulation()

    # written by hand, AUTO_FLOW_REDUCE_AUXNAME is not in released flopy
    with open(function_tmpdir / "test.wel", "w") as f:
        f.write("BEGIN options\n")
        f.write("  AUXILIARY  afrlen\n")
        f.write("  AUTO_FLOW_REDUCE  0.1\n")
        f.write("  AUTO_FLOW_REDUCE_AUXNAME  not_an_aux\n")
        f.write("END options\n\n")
        f.write("BEGIN dimensions\n")
        f.write("  MAXBOUND  1\n")
        f.write("END dimensions\n\n")
        f.write("BEGIN period  1\n")
        f.write("  1 2 2 -1.0 0.5\n")
        f.write("END period  1\n")

    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode != 0, (
        "mf6 should have failed on an unknown AUTO_FLOW_REDUCE_AUXNAME"
    )

    output = "\n".join(buff)
    assert "AUTO_FLOW_REDUCE_AUXNAME was specified as" in output
    assert "ERROR OCCURRED WHILE READING FILE 'test.wel'" in output
    assert "test.ghb" not in output


def test_lak_packagedata_bad_aux_error_no_crash(function_tmpdir, targets):
    """A LAK PACKAGEDATA aux value that is neither numeric nor a defined
    time-series name is reported as an input error."""
    mf6 = targets["mf6"]

    sim = get_minimal_gwf_simulation(str(function_tmpdir), exe=mf6)
    gwf = sim.get_model("test")
    flopy.mf6.ModflowGwflak(
        gwf,
        auxiliary=["concentration"],
        boundnames=True,
        nlakes=1,
        noutlets=0,
        packagedata=[(0, -0.4, 1, 0.0, "mylake")],
        connectiondata=[(0, 0, (0, 0, 1), "VERTICAL", 0.0, 10.0, 10.0, 0.5, 0.5)],
    )
    sim.write_simulation()

    # rewrite the PACKAGEDATA row with aux and boundname swapped -- "mylake"
    # (not numeric, not a TS6 name) ends up in the aux column.
    lak_file = function_tmpdir / "test.lak"
    lines = lak_file.read_text().splitlines(keepends=True)
    in_packagedata = False
    for i, line in enumerate(lines):
        stripped = line.strip().lower()
        if stripped.startswith("begin packagedata"):
            in_packagedata = True
            continue
        if stripped.startswith("end packagedata"):
            break
        if in_packagedata and stripped:
            lines[i] = "  1  -0.4  1  mylake  100.0\n"
    lak_file.write_text("".join(lines))

    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    output = "\n".join(buff)

    assert returncode != 0, "mf6 should have failed on a non-numeric LAK aux value"
    assert "SIGSEGV" not in output, (
        f"mf6 crashed instead of reporting an error:\n{output}"
    )
    assert 'Error converting "mylake" to a real number' in output, output
    assert "Error occurred while reading file 'test.lak'" in output


def test_solver_fail(function_tmpdir, targets):
    mf6 = targets["mf6"]

    with pytest.raises(RuntimeError):
        # test failed to converge
        imskwargs = {"inner_maximum": 1, "outer_maximum": 2}
        sim = get_minimal_gwf_simulation(
            str(function_tmpdir), exe=mf6, imskwargs=imskwargs
        )
        sim.write_simulation()
        err_str = [
            "Simulation convergence failure occurred 1 time(s).",
            "Premature termination of simulation.",
        ]
        run_mf6_error(str(function_tmpdir), mf6, err_str)


def test_fail_continue_success(function_tmpdir, targets):
    mf6 = targets["mf6"]

    # test continue but failed to converge
    tdiskwargs = {"nper": 1, "perioddata": [(10.0, 10, 1.0)]}
    imskwargs = {"inner_maximum": 1, "outer_maximum": 2}
    sim = get_minimal_gwf_simulation(
        str(function_tmpdir),
        exe=mf6,
        imskwargs=imskwargs,
        tdiskwargs=tdiskwargs,
    )
    sim.name_file.continue_ = True
    sim.write_simulation()
    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode == 0, "mf6 failed for simple model."

    final_message = "Simulation convergence failure occurred 10 time(s)."
    failure_message = f'mf6 did not terminate with "{final_message}"'
    assert final_message in buff[0], failure_message

    final_message = "Normal termination of simulation."
    failure_message = f'mf6 did not terminate with "{final_message}"'
    assert final_message in buff[0], failure_message


@pytest.mark.parametrize(
    "perioddata, err_strs",
    [
        # invalid period after a zero-length period
        (
            [(0.0, 1, 1.0), (-10.0, 1, 1.0)],
            ["PERLEN cannot be less than 0.0  for stress period 2"],
        ),
        (
            [(0.0, 1, 1.0), (10.0, 1, -2.0)],
            ["TSMULT must be greater than 0.0  for stress period 2"],
        ),
        (
            [(0.0, 1, 1.0), (10.0, 0, 1.0)],
            ["Number of time steps less than one  for stress period 2"],
        ),
        # zero-length period with an invalid tsmult
        (
            [(0.0, 2, -1.0)],
            ["TSMULT must be greater than 0.0  for stress period 1"],
        ),
        # all invalid periods are reported
        (
            [(10.0, 0, 1.0), (0.0, 1, 1.0), (-10.0, 1, 1.0)],
            [
                "Number of time steps less than one  for stress period 1",
                "PERLEN cannot be less than 0.0  for stress period 3",
            ],
        ),
    ],
)
def test_tdis_perioddata_errors(function_tmpdir, targets, perioddata, err_strs):
    mf6 = targets["mf6"]
    tdiskwargs = {"nper": len(perioddata), "perioddata": perioddata}
    sim = get_minimal_gwf_simulation(
        str(function_tmpdir), exe=mf6, tdiskwargs=tdiskwargs
    )
    sim.write_simulation()
    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode != 0, "mf6 did not fail for invalid TDIS period data."
    out = "\n".join(buff)
    for err_str in err_strs:
        assert err_str in out, f'mf6 did not report "{err_str}"'


def test_hfb_duplicate_connection_error(function_tmpdir, targets):
    """Two HFBs on one cell connection must be rejected, in either cell order.

    check_data() resolves each barrier's connection to a position in the model
    ja array and stores it in idxloc. Nothing checked that two barriers had
    resolved to the same connection, and the rest of the package assumes one
    barrier per connection: condsat_modify() saves condsat before overwriting
    it, so a second barrier on the same connection saved the value the first
    had already modified, and condsat_reset() then restored that instead of the
    original -- leaving condsat permanently barrier-corrected and drifting
    further every stress period. The non-Newton branch of hfb_fc() likewise
    read the matrix value it was about to overwrite, so the second barrier
    subtracted its correction from the diagonal a second time.
    """
    mf6 = targets["mf6"]

    sim = get_minimal_gwf_simulation(str(function_tmpdir), exe=mf6)
    gwf = sim.get_model("test")
    # barrier 2 repeats barrier 1; barrier 3 repeats it with the cells
    # reversed, which is the same symmetric connection
    hfb_data = [
        ((0, 2, 1), (0, 2, 2), 1.0e-3),
        ((0, 2, 1), (0, 2, 2), 1.0e-3),
        ((0, 2, 2), (0, 2, 1), 1.0e-3),
    ]
    flopy.mf6.ModflowGwfhfb(gwf, maxhfb=len(hfb_data), stress_period_data={0: hfb_data})
    sim.write_simulation()

    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode != 0, "mf6 should have failed on duplicate HFBs"

    output = "\n".join(buff)
    assert "HFB no. 1 and HFB no. 2 are both between cells" in output, output
    assert "HFB no. 1 and HFB no. 3 are both between cells" in output, output
    assert "Only one HFB can be assigned to a cell connection." in output, output
    assert "ERROR OCCURRED WHILE READING FILE 'test.hfb'" in output, output


def test_hfb_duplicate_connection_error_inactive_cell(function_tmpdir, targets):
    """The barrier numbers in the duplicate error count active barriers only.

    source_data() drops a barrier attached to an inactive (IDOMAIN) cell with
    a warning and numbers the remaining barriers consecutively, so the
    "HFB no." reported by check_data() is the position among the active
    barriers -- the same numbering the package prints with PRINT_INPUT -- not
    the input row. With the inactive barrier in row 1 and duplicates in rows 2
    and 3, the error must name HFB no. 1 and 2.
    """
    mf6 = targets["mf6"]

    sim = get_minimal_gwf_simulation(str(function_tmpdir), exe=mf6)
    gwf = sim.get_model("test")
    # barrier 1 touches the inactive cell and is excluded with a warning;
    # barriers 2 and 3 are duplicates and become active barriers 1 and 2
    hfb_data = [
        ((0, 1, 1), (0, 1, 2), 1.0e-3),
        ((0, 2, 1), (0, 2, 2), 1.0e-3),
        ((0, 2, 1), (0, 2, 2), 1.0e-3),
    ]
    flopy.mf6.ModflowGwfhfb(gwf, maxhfb=len(hfb_data), stress_period_data={0: hfb_data})
    # deactivate the cell after the package is built: flopy rejects a cellid
    # in an inactive cell, mf6 excludes the barrier with a warning
    idomain = np.ones(
        (gwf.dis.nlay.get_data(), gwf.dis.nrow.get_data(), gwf.dis.ncol.get_data()),
        dtype=int,
    )
    idomain[0, 1, 1] = 0
    gwf.dis.idomain.set_data(idomain)
    sim.write_simulation()

    returncode, buff = run_mf6([mf6], str(function_tmpdir))
    assert returncode != 0, "mf6 should have failed on duplicate HFBs"

    output = "\n".join(buff)
    assert "HFB no. 1 and HFB no. 2 are both between cells" in output, output
    assert "HFB no. 2 and HFB no. 3" not in output, output
    assert "ERROR OCCURRED WHILE READING FILE 'test.hfb'" in output, output
