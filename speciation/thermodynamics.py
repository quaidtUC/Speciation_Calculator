"""Binding polynomial and species-fraction calculations."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from speciation.config import Inputs


def binding_polynomial(L: float, inp: Inputs) -> float:
    """
    Partition function Q([L], [H+]) for the 10-species Zn-methylimidazole system.

    Q = 1 + sum(beta_{1,0,n} [L]^n, n=1..6)
          + beta_{MH-1A3} [L]^3 [H+]^-1
          + beta_{MH-1A4} [L]^4 [H+]^-1
          + beta_{MH-2A4} [L]^4 [H+]^-2
    """
    Lp = np.array([L**n for n in range(1, 7)])
    term_bind = float(np.dot(inp.beta_bind, Lp))
    term_MH1A3 = inp.beta_MH1A3 * (L**3) / inp.H
    term_MH1A4 = inp.beta_MH1A4 * (L**4) / inp.H
    term_MH2A4 = inp.beta_MH2A4 * (L**4) / (inp.H**2)
    return 1.0 + term_bind + term_MH1A3 + term_MH1A4 + term_MH2A4


def species_fractions(L: float, inp: Inputs) -> tuple[NDArray[np.float64], float]:
    """
    Compute mole fractions for all 10 species.

    Returns (fractions, Q) where fractions are indexed as:
        [0] M        -- free Zn(II)
        [1] MA1      -- mono-imidazole
        [2] MA2      -- bis-imidazole
        [3] MA3      -- tris-imidazole
        [4] MA4      -- tetrakis-imidazole
        [5] MA5      -- pentakis-imidazole
        [6] MA6      -- hexakis-imidazole
        [7] MH-1A3   -- tris-hydroxo  (catalytic)
        [8] MH-1A4   -- tetrakis-hydroxo  (catalytic)
        [9] MH-2A4   -- tetrakis-dihydroxo
    """
    Q = binding_polynomial(L, inp)
    f = np.zeros(10)
    f[0] = 1.0 / Q
    for n in range(1, 7):
        f[n] = inp.beta_bind[n - 1] * (L**n) / Q
    f[7] = inp.beta_MH1A3 * (L**3) / inp.H / Q
    f[8] = inp.beta_MH1A4 * (L**4) / inp.H / Q
    f[9] = inp.beta_MH2A4 * (L**4) / (inp.H**2) / Q
    return f, Q
