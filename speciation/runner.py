"""Model execution pipeline: run speciation model, write outputs, and report."""

from __future__ import annotations

import copy
import math
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

from speciation.config import Inputs, build_inputs
from speciation.kinetics import (
    apply_right_tail_damping,
    attach_observed_metrics,
    build_phi_table,
    compute_rows,
    fit_KI_from_points,
    fit_speciation_correction,
)
from speciation.plotting import plot_overlays, plot_sensitivity_overlay


def run_model_pipeline(
    cfg: Dict, KI_value: float
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float], Inputs]:
    """Execute the full speciation-kinetics pipeline for a given config and KI."""
    full, summary, inp = compute_rows(cfg, KI_value)
    summary, damping_info = apply_right_tail_damping(summary, cfg)
    summary = attach_observed_metrics(summary, cfg)

    K_comp = float(cfg.get("right_tail_damping", {}).get("K_comp", 0.0))
    if K_comp <= 0:
        summary["k_final_mass_action"] = summary["k_inhib_with_aq_base"]
    else:
        summary["k_final_mass_action"] = (
            summary["k_inhib_with_aq_base"]
            / (1.0 + K_comp * summary["L_free_mM"])
        )
    summary["Phi"] = summary["k_final"] / summary["k_inner"].replace(0.0, np.nan)

    return full, summary, damping_info, inp


def run_model(cfg: Dict) -> None:
    """Run the complete model: compute, write outputs, print summary, plot."""
    out_dir = Path(cfg["output_dir"]).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    # Determine KI
    if cfg.get("KI_mode", "fixed") == "fit_from_points":
        KI_used = fit_KI_from_points(cfg)
    else:
        KI_used = float(cfg.get("KI_Minv", 0.0))

    # Run pipeline
    full, summary, damping_info, inp = run_model_pipeline(cfg, KI_used)
    phi_table = build_phi_table(summary)
    corr_fit = fit_speciation_correction(summary)

    # Write CSVs
    prefix = cfg.get("output_prefix", "")
    full.to_csv(out_dir / f"{prefix}full_speciation_all_compositions.csv", index=False)
    summary.to_csv(
        out_dir / f"{prefix}prediction_summary_by_ratio.csv", index=False
    )

    phi_path = None
    if cfg.get("make_phi_table", True):
        phi_path = out_dir / f"{prefix}phi_correction.csv"
        phi_table.to_csv(phi_path, index=False)
        phi_table[["L:Zn", "Phi_stage1"]].to_csv(
            out_dir / f"{prefix}phi_stage1_correction.csv", index=False
        )

    summary[["L:Zn", "L_free_mM", "Psi", "k_corrected"]].to_csv(
        out_dir / f"{prefix}speciation_correction.csv", index=False
    )

    stage_tbl = {
        "stage1_speciation.csv": "k_spec",
        "stage2_inhib.csv": "k_inhib_no_aq",
        "stage3_final_logistic.csv": "k_final",
        "stage4_final_mass_action.csv": "k_final_mass_action",
    }
    for fname, col in stage_tbl.items():
        out = summary[["L:Zn", col, "k_obs"]].rename(columns={col: "k_stage"})
        out.to_csv(out_dir / fname, index=False)

    # Console summary
    _print_report(cfg, inp, corr_fit, summary, damping_info, phi_path, out_dir, prefix)

    # Plots
    if cfg.get("make_plots", False):
        figs = plot_overlays(summary, cfg, out_dir)
        print("\n=== OVERLAY FIGURES ===")
        for p in figs:
            print("Wrote", p)

        _run_sensitivity_analysis(cfg, summary, KI_used, out_dir)


def _print_report(
    cfg: Dict,
    inp: Inputs,
    corr_fit: Dict,
    summary: pd.DataFrame,
    damping_info: Dict,
    phi_path,
    out_dir: Path,
    prefix: str,
) -> None:
    """Print model constants and diagnostics to the console."""
    # Extra header for ionic-strength-corrected runs
    is_cfg = cfg.get("ionic_strength", {})
    if is_cfg.get("enable", False):
        print("=== CORRECTIONS APPLIED ===")
        print(f"  [Zn] post-mixing: {cfg['Zn_totals_mM']} mM")
        print(
            f"  pKa(M-OH2) = {cfg['pKa_M_OH2']:.3f}"
            "  (Table 2 self-consistent: 9.214 - 0.157)"
        )
        print(
            f"  Ionic strength: I_ref={is_cfg['I_ref']:.3f}"
            f" \u2192 I_exp={is_cfg['I_exp']:.3f} M (Davies)"
        )
        print()

    print("=== MODEL CONSTANTS (effective) ===")
    print(f"pH = {inp.pH:.2f},  \u03b8_OH = {inp.theta_OH:.3f}")
    print(
        "logK stepwise =",
        ", ".join(f"{v:.3f}" for v in cfg["logK_stepwise"]),
    )
    pka_note = f"logβ(MA3) - pKa={cfg['pKa_M_OH2']:.3f}"
    print(f"log β(MH^-1A3) = {inp.log_beta_MH1A3:.3f}  (derived: {pka_note})")
    print(
        f"log β(MH^-1A4) = {inp.log_beta_MH1A4:.3f}"
        f"  (mode: {cfg['beta_MH1A4_mode']})"
    )
    print(f"log β(MH^-2A4) = {inp.log_beta_MH2A4:.3f}")
    print(f"[HCO3-]_bulk \u2248 {inp.HCO3_bulk_M * 1e3:.2f} mM (from buffer)")
    print(
        f"Initial-rate window t_obs = {inp.t_obs_s:.3f} s,"
        f"  [CO2] = {inp.CO2_sat_M:.4f} M"
    )
    print(f"KI (product inhibition) = {inp.KI:.2f} M^-1")
    print(
        f"Speciation correction (logistic): "
        f"A={corr_fit['A']:.2f}, Lc={corr_fit['Lc']:.2f} mM, "
        f"m={corr_fit['m']:.2f}, R^2={corr_fit['r2']:.3f}"
    )

    # Apex diagnostics
    apex_ratio = 15.0
    apex_rows = summary.loc[np.isclose(summary["L:Zn"].values, apex_ratio)]
    if not apex_rows.empty:
        apex = apex_rows.iloc[0]
        print(
            f"Apex (15:1): "
            f"f_active={float(apex['f_active_with_aq']):.3f}, "
            f"k_inner={float(apex['k_inner']):.1f}, "
            f"HCO3_eq={float(apex['HCO3_eq_M']) * 1e3:.2f} mM, "
            f"f_init={float(apex['f_init']):.3f}, "
            f"HCO3_prod={float(apex['HCO3_prod_M']) * 1e3:.2f} mM, "
            f"HCO3_eff={float(apex['HCO3_eff_M']) * 1e3:.2f} mM, "
            f"denom={float(apex['denom_with_aq']):.3f}, "
            f"C(L)={float(apex['damping_factor']):.3f}, "
            f"k_spec={float(apex['k_spec']):.1f}, "
            f"k_inhib_no_aq={float(apex['k_inhib_no_aq']):.1f}, "
            f"k_final={float(apex['k_final']):.1f}, "
            f"Phi={float(apex['Phi']):.3f}"
        )

    print(f"Aquation enable = {inp.aquation_enable},  L_ref_mM = {inp.L_ref_mM:.1f}")
    print(f"Second-sphere enable = {inp.ss_enable}, KB = {inp.KB:.1f} M^-1")
    if (
        damping_info.get("mode") == "logistic_l"
        and damping_info.get("Lc_mM") is not None
    ):
        print(
            f"Right-tail damping Lc \u2248 {damping_info['Lc_mM']:.1f} mM"
            f" (m = {damping_info.get('exponent', 1.5):.2f})"
        )

    print("\n=== FILES WRITTEN ===")
    print("Full table :", out_dir / f"{prefix}full_speciation_all_compositions.csv")
    print("Summary    :", out_dir / f"{prefix}prediction_summary_by_ratio.csv")
    if phi_path:
        print("Phi table  :", phi_path)
    print("Speciation correction :", out_dir / f"{prefix}speciation_correction.csv")


def _run_sensitivity_analysis(
    cfg: Dict,
    summary_base: pd.DataFrame,
    KI_used: float,
    out_dir: Path,
) -> None:
    """Run sensitivity variations and write overlay plots."""
    variations = [
        ("pH_minus_0_1", {"pH": cfg["pH"] - 0.1}, "Sensitivity: pH - 0.1"),
        ("pH_plus_0_1", {"pH": cfg["pH"] + 0.1}, "Sensitivity: pH + 0.1"),
        (
            "CO2_minus20",
            {
                "initial_rate_inhibitor": {
                    "CO2_sat_M": cfg["initial_rate_inhibitor"]["CO2_sat_M"] * 0.8
                }
            },
            "Sensitivity: [CO2] \u00d7 0.8",
        ),
        (
            "CO2_plus20",
            {
                "initial_rate_inhibitor": {
                    "CO2_sat_M": cfg["initial_rate_inhibitor"]["CO2_sat_M"] * 1.2
                }
            },
            "Sensitivity: [CO2] \u00d7 1.2",
        ),
    ]

    for label, updates, title in variations:
        cfg_var = copy.deepcopy(cfg)
        for key, value in updates.items():
            if isinstance(value, dict) and isinstance(cfg_var.get(key), dict):
                cfg_var[key].update(value)
            else:
                cfg_var[key] = value
        _, summary_var, _, _ = run_model_pipeline(cfg_var, KI_used)
        plot_sensitivity_overlay(
            summary_base,
            summary_var,
            out_dir,
            f"overlay_sensitivity_{label}.png",
            title,
            cfg.get("observed_k", {}),
            cfg.get("observed_se", {}),
        )
