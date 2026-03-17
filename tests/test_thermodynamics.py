"""Tests for the thermodynamic partition function and species fractions."""

import numpy as np
import pytest

from speciation.config import DEFAULT_CONFIG, build_inputs
from speciation.thermodynamics import binding_polynomial, species_fractions


@pytest.fixture
def inp():
    return build_inputs(DEFAULT_CONFIG, KI_override=0.0)


class TestBindingPolynomial:
    def test_always_ge_one(self, inp):
        """Q includes the free-metal term (1), so Q >= 1 for any [L] >= 0."""
        for L in [0.0, 1e-10, 1e-5, 1e-3, 0.1, 1.0]:
            assert binding_polynomial(L, inp) >= 1.0

    def test_increases_with_ligand(self, inp):
        """Adding more ligand should increase the partition function."""
        Q_low = binding_polynomial(1e-5, inp)
        Q_high = binding_polynomial(1e-2, inp)
        assert Q_high > Q_low


class TestSpeciesFractions:
    def test_fractions_sum_to_one(self, inp):
        """All 10 species fractions must sum to 1.0 at any [L]."""
        for L in [1e-6, 1e-4, 1e-3, 0.01, 0.1]:
            f, _ = species_fractions(L, inp)
            assert f.shape == (10,)
            assert abs(f.sum() - 1.0) < 1e-12

    def test_free_metal_dominates_at_low_L(self, inp):
        """At very low [L], essentially all zinc is free M."""
        f, _ = species_fractions(1e-12, inp)
        assert f[0] > 0.999

    def test_higher_complexes_at_high_L(self, inp):
        """At high [L], higher-denticity complexes should dominate."""
        f, _ = species_fractions(0.5, inp)
        # MA4 + MA5 + MA6 + hydroxo species should be substantial
        high_denticity = f[4] + f[5] + f[6] + f[8] + f[9]
        assert high_denticity > 0.5

    def test_all_fractions_nonnegative(self, inp):
        """No species fraction should ever be negative."""
        for L in [0.0, 1e-8, 1e-4, 0.01, 0.5]:
            f, _ = species_fractions(L, inp)
            assert np.all(f >= 0.0)
