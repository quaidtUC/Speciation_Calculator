"""Mass-balance solver for free-ligand concentration."""

from __future__ import annotations

import numpy as np

from speciation.config import Inputs
from speciation.thermodynamics import species_fractions


def ligand_residual(L: float, M_tot: float, L_tot: float, inp: Inputs) -> float:
    """
    Residual of the ligand mass balance (zero at the solution).

    L_tot = [L] + [LH+] + sum(nu_i * [species_i])
    """
    ratio_LH = 10.0 ** (inp.pKa_LH - inp.pH)  # [LH+] / [L]
    f, _ = species_fractions(L, inp)
    conc = M_tot * f[1:]  # exclude free metal
    #            MA1 MA2 MA3 MA4 MA5 MA6 MH-1A3 MH-1A4 MH-2A4
    nu = np.array([1, 2, 3, 4, 5, 6, 3, 4, 4], dtype=float)
    bound_L = float(np.dot(nu, conc))
    return L_tot - (L + ratio_LH * L + bound_L)


def solve_free_ligand(M_tot: float, L_tot: float, inp: Inputs) -> float:
    """
    Solve for [L]_free via bisection on the ligand mass balance.

    Automatically expands the upper bound if necessary.
    """
    a, b = 0.0, max(L_tot, 1e-16)
    fb = ligand_residual(b, M_tot, L_tot, inp)
    it = 0
    while fb > 0 and it < 200:
        b = 1.5 * (b + L_tot)
        fb = ligand_residual(b, M_tot, L_tot, inp)
        it += 1
    for _ in range(inp.max_iter):
        m = 0.5 * (a + b)
        fm = ligand_residual(m, M_tot, L_tot, inp)
        if abs(fm) < inp.tol:
            return m
        if fm > 0:
            a = m
        else:
            b = m
    return 0.5 * (a + b)
