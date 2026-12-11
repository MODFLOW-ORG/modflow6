"""
Test that PRP and PRT Output Control options removed in version 6.6.0 are
reported by name as unrecognized input.
"""

import flopy
import pytest

cases = {
    "prp-release-times": ("prp", "RELEASE_TIMES 0.5"),
    "oc-track-times": ("oc", "TRACK_TIMES 0.5"),
}


@pytest.mark.parametrize("case", cases)
def test_prt_removed_options(function_tmpdir, targets, case):
    ftype, line = cases[case]
    sim = flopy.mf6.MFSimulation(sim_ws=str(function_tmpdir), exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=1, ncol=3)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    prp = flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (0, 0, 0), 0.5, 0.5, 0.5)],
        perioddata={0: ["FIRST"]},
    )
    oc = flopy.mf6.ModflowPrtoc(prt)
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", "gwf.hds")])
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)

    # add the removed option to the OPTIONS block
    fpth = function_tmpdir / (prp.filename if ftype == "prp" else oc.filename)
    text = fpth.read_text()
    if "BEGIN options" in text:
        text = text.replace("BEGIN options\n", f"BEGIN options\n  {line}\n", 1)
    else:
        text = f"BEGIN options\n  {line}\nEND options\n\n" + text
    fpth.write_text(text)

    success, buff = sim.run_simulation(silent=True, report=True)
    assert not success
    tag = line.split()[0]
    assert f'Input file tag not found: "{tag}"' in " ".join(" ".join(buff).split())
