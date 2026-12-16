"""
Test IMS input for two solution groups, one solution each.

- each solution reads its own IMS file, including the INNER_RCLOSE and
  NO_PTC records with an optional untagged value
- MXITER greater than one for a group with a single solution is an error
  that names that group
- a comment may follow the group number in a block header; other text is
  an error
"""

import flopy
import numpy as np
import pytest

IMS2 = """BEGIN options
  NO_PTC FIRST
END options

BEGIN nonlinear
  OUTER_DVCLOSE 1.0e-9
  OUTER_MAXIMUM 7
END nonlinear

BEGIN linear
  INNER_MAXIMUM 30
  INNER_DVCLOSE 1.0e-9
  INNER_RCLOSE 1.0e-6 STRICT
  LINEAR_ACCELERATION bicgstab
END linear
"""

# MXITER and the text after the number in the second group's header
cases = {
    "two-groups": (1, "  # second group", None),
    "mxiter": (
        2,
        "",
        "MXITER is set to 2 but there is only one solution in SOLUTION GROUP 2.",
    ),
    "header-text": (1, " junk", 'Unexpected text "junk" in block header.'),
}


def build_model(sim, name, hleft):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3)
    flopy.mf6.ModflowGwfic(gwf, strt=hleft)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), hleft], [(0, 0, 2), 0.0]]
    )
    flopy.mf6.ModflowGwfoc(
        gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "LAST")]
    )
    return gwf


@pytest.mark.parametrize("case", cases)
def test_solution_groups(function_tmpdir, targets, case):
    mxiter, header2, errmsg = cases[case]
    ws = function_tmpdir
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    names = {"m1": 1.0, "m2": 2.0}
    gwfs = {name: build_model(sim, name, h) for name, h in names.items()}
    ims1 = flopy.mf6.ModflowIms(
        sim, filename="m1.ims", outer_dvclose=1e-9, inner_dvclose=1e-9
    )
    ims2 = flopy.mf6.ModflowIms(sim, filename="m2.ims")
    sim.register_ims_package(ims1, ["m1"])
    sim.register_ims_package(ims2, ["m2"])
    sim.write_simulation(silent=True)

    # one solution in each of two solution groups
    nam = ws / "mfsim.nam"
    text = nam.read_text()
    start = text.index("BEGIN solutiongroup")
    text = (
        text[:start]
        + "BEGIN solutiongroup 1 ! first group\n  IMS6 m1.ims m1\n"
        + "END solutiongroup 1\n\n"
        + f"BEGIN solutiongroup 2{header2}\n  MXITER {mxiter}\n  IMS6 m2.ims m2\n"
        + "END solutiongroup 2\n"
    )
    nam.write_text(text)
    (ws / "m2.ims").write_text(IMS2)

    success, buff = sim.run_simulation(silent=True, report=True)
    if errmsg is not None:
        out = " ".join(" ".join(buff).split())
        assert not success
        assert errmsg in out, out
        return
    assert success, "\n".join(buff)

    # each solution reports its own settings
    lst = (ws / "mfsim.lst").read_text()
    for sln in ("SLN_1", "SLN_2"):
        assert f"__INPUT__/{sln}/IMS" in lst
    assert "MAXIMUM NUMBER OF OUTER ITERATIONS        (MXITER) = 7" in lst
    assert "PSEUDO-TRANSIENT CONTINUATION DISABLED FOR THE FIRST" in lst
    # STRICT applies to the second solution only
    rclose = [
        ln.split("=")[1].strip()
        for ln in lst.splitlines()
        if "RESIDUAL CONVERGENCE OPTION" in ln
    ]
    assert rclose == ["0", "1"]

    # each model is a linear head profile between its constant heads
    for name, hleft in names.items():
        head = flopy.utils.HeadFile(ws / f"{name}.hds").get_data().ravel()
        assert np.allclose(head, [hleft, hleft / 2, 0.0], atol=1e-6)
