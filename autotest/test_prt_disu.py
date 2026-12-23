"""
Test that a PRT model with a DISU package is rejected.
"""

import flopy
import numpy as np
from flopy.utils.gridutil import get_disu_kwargs


def test_prt_disu_not_supported(function_tmpdir, targets):
    sim = flopy.mf6.MFSimulation(sim_ws=str(function_tmpdir), exe_name=targets["mf6"])
    flopy.mf6.ModflowTdis(sim)

    # flopy has no DISU package for PRT, so the PRT model uses the GWF model's
    disu = get_disu_kwargs(
        1, 1, 3, np.ones(3), np.ones(1), 1.0, [0.0], return_vertices=True
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdisu(gwf, filename="grid.disu", **disu)
    flopy.mf6.ModflowGwfic(gwf)
    flopy.mf6.ModflowGwfnpf(gwf)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_solution_package(ims, [gwf.name])

    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)

    nam = function_tmpdir / "prt.nam"
    text = nam.read_text()
    assert "BEGIN packages\n" in text
    nam.write_text(
        text.replace("BEGIN packages\n", "BEGIN packages\n  DISU6  grid.disu\n")
    )

    success, buff = sim.run_simulation(silent=True, report=True)
    assert not success
    err = "Model package type not supported [model=PRT, type=DISU6]"
    assert err in " ".join(" ".join(buff).split())
