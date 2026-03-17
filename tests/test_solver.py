"""Tests for the free-ligand mass-balance solver."""

import numpy as np
import pytest

from speciation.config import DEFAULT_CONFIG, build_inputs
from speciation.solver import ligand_residual, solve_free_ligand


@pytest.fixture
def inp():
    return build_inputs(DEFAULT_CONFIG, KI_override=0.0)


class TestSolveFreeL:
    def test_solution_satisfies_mass_balance(self, inp):
        """The solved [L]_free should make the residual effectively zero."""
        M_tot = 0.5e-3  # 0.5 mM Zn
        for ratio in [4, 15, 50, 250]:
            L_tot = ratio * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            resid = ligand_residual(L_free, M_tot, L_tot, inp)
            assert abs(resid) < 1e-12, f"Residual too large at ratio {ratio}"

    def test_free_L_within_bounds(self, inp):
        """[L]_free must be between 0 and L_total."""
        M_tot = 1.0e-3
        for ratio in [3, 10, 100]:
            L_tot = ratio * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            assert 0 <= L_free <= L_tot * 1.01  # small tolerance

    def test_free_L_approaches_total_at_high_ratio(self, inp):
        """At extreme ligand excess, most ligand is unbound (free + protonated)."""
        M_tot = 0.25e-3
        L_tot = 1000 * M_tot  # 1000:1 ratio
        L_free = solve_free_ligand(M_tot, L_tot, inp)
        # At pH 9, ~6% of free ligand is protonated (pKa 7.2), so
        # [L] + [LH+] accounts for nearly all L_tot.
        ratio_LH = 10.0 ** (inp.pKa_LH - inp.pH)
        unbound_fraction = L_free * (1 + ratio_LH) / L_tot
        assert unbound_fraction > 0.99

    def test_free_L_increases_with_ratio(self, inp):
        """More total ligand should yield more free ligand."""
        M_tot = 0.5e-3
        L_prev = 0.0
        for ratio in [3, 10, 50, 250]:
            L_tot = ratio * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            assert L_free > L_prev
            L_prev = L_free
