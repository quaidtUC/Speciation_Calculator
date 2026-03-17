"""Tests for kinetics calculations and the full model pipeline."""

import numpy as np
import pandas as pd
import pytest

from speciation.config import DEFAULT_CONFIG
from speciation.kinetics import (
    aquation_alpha_ratio,
    compute_rows,
    damping_logistic_L,
)
from speciation.runner import run_model_pipeline


class TestPhysicsHelpers:
    def test_aquation_at_L_ref(self):
        """At L_free = L_ref, the aquation ratio should equal 1.0."""
        assert abs(aquation_alpha_ratio(75.0, 75.0) - 1.0) < 1e-10

    def test_aquation_penalty_only_clips(self):
        """In penalty-only mode, the ratio should never exceed 1.0."""
        for L in [1.0, 10.0, 50.0, 200.0]:
            assert aquation_alpha_ratio(L, 75.0, penalty_only=True) <= 1.0 + 1e-15

    def test_damping_returns_one_when_disabled(self):
        """With Lc=None, the damping factor should be 1.0 (no effect)."""
        assert damping_logistic_L(100.0, None, 1.5) == 1.0

    def test_damping_decreases_with_L(self):
        """The logistic damping should decrease as [L] increases."""
        Lc = 50.0
        d_low = damping_logistic_L(10.0, Lc, 1.5)
        d_high = damping_logistic_L(200.0, Lc, 1.5)
        assert d_low > d_high

    def test_damping_at_Lc_equals_half(self):
        """At L = Lc with exponent 1, the damping factor should be 0.5."""
        assert abs(damping_logistic_L(50.0, 50.0, 1.0) - 0.5) < 1e-10


class TestComputeRows:
    def test_returns_expected_columns(self):
        """The summary DataFrame should contain all key output columns."""
        _, summary, _ = compute_rows(DEFAULT_CONFIG, KI_value=0.0)
        required = ["L:Zn", "L_free_mM", "k_spec", "k_inner", "f3_oh", "f4_raw"]
        for col in required:
            assert col in summary.columns, f"Missing column: {col}"

    def test_rates_are_nonnegative(self):
        """All predicted rate constants should be non-negative."""
        _, summary, _ = compute_rows(DEFAULT_CONFIG, KI_value=0.0)
        for col in ["k_spec", "k_inner", "k_inhib_no_aq", "k_inhib_with_aq_base"]:
            assert (summary[col] >= 0).all(), f"Negative values in {col}"

    def test_correct_number_of_ratios(self):
        """Output should have one row per ligand:Zn ratio."""
        _, summary, _ = compute_rows(DEFAULT_CONFIG, KI_value=0.0)
        assert len(summary) == len(DEFAULT_CONFIG["ratios_L_to_Zn"])


class TestRegression:
    """Verify that the refactored code produces identical output to the original."""

    EXPECTED = {
        3.0: {"k_spec": 13.188, "L_free_mM": 1.354},
        15.0: {"k_spec": 291.632, "L_free_mM": 6.925},
        250.0: {"k_spec": 349.426, "L_free_mM": 140.653},
    }

    def test_key_values_match_baseline(self):
        _, summary, _, _ = run_model_pipeline(DEFAULT_CONFIG, KI_value=0.0)
        for ratio, expected in self.EXPECTED.items():
            row = summary.loc[np.isclose(summary["L:Zn"], ratio)].iloc[0]
            assert abs(row["k_spec"] - expected["k_spec"]) < 0.01, (
                f"k_spec mismatch at {ratio}:1"
            )
            assert abs(row["L_free_mM"] - expected["L_free_mM"]) < 0.01, (
                f"L_free mismatch at {ratio}:1"
            )
