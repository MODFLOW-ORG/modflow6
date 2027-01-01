"""
Independent water balance for one-row SWI models, used by the SWI tests.

The interface elevation saved by the SWI Package is calculated from the heads,
so comparing the two does not show whether the heads are right. The function
here recalculates the flows and storage changes of one fluid from the saved
heads, with equations written separately from the Fortran code. Heads
calculated with a wrong conductance or storage term do not satisfy them.
"""

import numpy as np


def zone_thickness(head, zeta, top, botm, fluid, convertible):
    """Thickness of the freshwater or saltwater zone in each cell."""
    if fluid == "salt":
        ztop = np.minimum(top, head) if convertible else top
        return np.clip(zeta, botm, ztop) - botm
    water_table = np.clip(head, botm, top) if convertible else top
    return water_table - np.clip(zeta, botm, water_table)


def horizontal_flow(head, thk, column, k, delr, delc, cellthk, newton):
    """Flow from cell j + 1 to cell j for every pair of cells in the row.

    With Newton, the conductance is the full-cell conductance (harmonic mean of
    transmissivity) times the zone fraction of the cell with the higher head.
    Without it, the conductance is the harmonic-mean conductance of the water
    column minus that of the saltwater column. `column` is the water-column
    thickness.
    """

    def harmonic(b):
        tn, tm = k * b[..., :-1], k * b[..., 1:]
        ln, lm = 0.5 * delr[:-1], 0.5 * delr[1:]
        denom = tn * lm + tm * ln
        return np.divide(
            delc * tn * tm, denom, out=np.zeros_like(denom), where=denom > 0.0
        )

    dh = head[..., 1:] - head[..., :-1]
    csat = harmonic(cellthk)
    if newton:
        frac = thk / cellthk
        cond = csat * np.where(dh > 0.0, frac[..., 1:], frac[..., :-1])
    else:
        cond = harmonic(column) - harmonic(column - thk)
    # conductance of the 0.001-unit minimum zone thickness
    cond = np.maximum(
        cond, csat * 1.0e-3 / np.minimum(cellthk[..., :-1], cellthk[..., 1:])
    )
    return cond * dh


def column_residual(
    head,
    zeta,
    top,
    botm,
    k,
    delr,
    delc=1.0,
    fluid="fresh",
    convertible=True,
    newton=True,
    source=0.0,
    old=None,
    dt=1.0,
    sy=0.0,
):
    """Inflow minus storage change for each column of cells.

    Arrays have shape (nlay, ncol). `zeta` is the interface elevation, which
    need not be limited to the cell. `source` is the stress-package inflow for
    each column. `old` is the (head, zeta) pair of the previous time, or None
    for steady state. Specific storage is not included. Layers are summed, so
    vertical flow between them cancels.
    """
    shape = head.shape
    delr = np.broadcast_to(np.asarray(delr, dtype=float), shape[-1:])
    top = np.broadcast_to(np.asarray(top, dtype=float), shape)
    botm = np.broadcast_to(np.asarray(botm, dtype=float), shape)
    cellthk = top - botm

    thk = zone_thickness(head, zeta, top, botm, fluid, convertible)
    column = np.clip(head, botm, top) - botm if convertible else cellthk
    q = horizontal_flow(head, thk, column, k, delr, delc, cellthk, newton)
    res = np.zeros(shape)
    res[..., :-1] += q
    res[..., 1:] -= q
    if old is not None:
        head0, zeta0 = old
        thk0 = zone_thickness(head0, zeta0, top, botm, fluid, convertible)
        area = delr * delc
        res -= area * sy * (thk - thk0) / dt
    return res.sum(axis=0) + source
