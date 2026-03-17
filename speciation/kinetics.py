"""Kinetic rate calculations, inhibition, damping, and fitting routines."""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from speciation.config import Inputs, build_inputs
from speciation.solver import solve_free_ligand
from speciation.thermodynamics import species_fractions


# ──────────────────────────────────────────────────────────
# Physics helpers
# ──────────────────────────────────────────────────────────
def aquation_alpha_ratio(
    L_free_mM: float, L_ref_mM: float, penalty_only: bool = False
) -> float:
    """Relative aquation factor; penalty_only clips enhancement above 1."""
    if L_ref_mM <= 0:
        return 1.0
    rel = (L_ref_mM / (L_ref_mM + max(L_free_mM, 1e-18))) / 0.5
    if penalty_only:
        return min(1.0, rel)
    return rel


def damping_logistic_L(
    L_free_mM: float, Lc_mM: Optional[float], exponent: float
) -> float:
    """Logistic damping: C(L) = 1 / (1 + (L/Lc)^m)."""
    if Lc_mM is None or Lc_mM <= 0:
        return 1.0
    x = (max(L_free_mM, 0.0) / Lc_mM) ** max(exponent, 1e-6)
    return 1.0 / (1.0 + x)


# ──────────────────────────────────────────────────────────
# Core computation
# ──────────────────────────────────────────────────────────
def compute_rows(
    cfg: Dict, KI_value: float
) -> Tuple[pd.DataFrame, pd.DataFrame, Inputs]:
    """
    Compute per-Zn speciation rows and per-ratio summary for a given KI value.

    Returns (full_dataframe, summary_dataframe, inputs).
    """
    inp = build_inputs(cfg, KI_override=KI_value)

    ratios = [float(x) for x in cfg["ratios_L_to_Zn"]]
    Zn_totals_mM = [float(x) for x in cfg["Zn_totals_mM"]]

    rows = []
    for Zn_mM in Zn_totals_mM:
        M_tot = Zn_mM * 1e-3
        for r in ratios:
            L_tot = r * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            f, _ = species_fractions(L_free, inp)

            f3_oh = f[7]       # MH-1A3 (explicit)
            f4_raw = f[8]      # MH-1A4 (explicit)
            L_free_mM = L_free * 1e3
            alpha_ratio = (
                aquation_alpha_ratio(
                    L_free_mM, inp.L_ref_mM, inp.aquation_penalty_only
                )
                if inp.aquation_enable
                else 1.0
            )
            f4_oh_eff = f4_raw * alpha_ratio

            f2_oh = f[2] * inp.theta_OH
            f_active = f2_oh + f3_oh + f4_oh_eff
            f_active_no_aq = f2_oh + f3_oh + f4_raw
            k2_part = inp.k_MA2_OH * f2_oh
            k3_part = inp.k_MA3_OH * f3_oh
            k4_part_raw = inp.k_MA4_OH * f4_raw
            k4_part_aq = inp.k_MA4_OH * f4_oh_eff
            k_inner = k2_part + k3_part + k4_part_aq
            k_inner_no_aq = k2_part + k3_part + k4_part_raw

            cat_M = M_tot
            CO2_M = inp.CO2_sat_M
            tobs = inp.t_obs_s

            f_init = 1.0 - math.exp(-0.12 * tobs)
            HCO3_eq = inp.HCO3_bulk_M
            HCO3_prod = k_inner * cat_M * CO2_M * tobs
            HCO3_prod_no_aq = k_inner_no_aq * cat_M * CO2_M * tobs

            if inp.use_initial_rate:
                HCO3_eff = f_active * (f_init * HCO3_eq + HCO3_prod)
                HCO3_eff_no_aq = f_active_no_aq * (
                    f_init * HCO3_eq + HCO3_prod_no_aq
                )
            else:
                HCO3_eff = f_active * HCO3_eq
                HCO3_eff_no_aq = f_active_no_aq * HCO3_eq

            k_spec = k2_part + k3_part + k4_part_raw
            k_no_aq = k_spec
            k_aq = k2_part + k3_part + k4_part_aq

            denom_no_aq = 1.0 + inp.KI * HCO3_eff_no_aq
            denom_with_aq = 1.0 + inp.KI * HCO3_eff
            k_inhib_no_aq = k_no_aq / denom_no_aq
            k_inhib_with_aq_base = k_aq / denom_with_aq
            k2_over_denom = k2_part / denom_with_aq
            k3_over_denom = k3_part / denom_with_aq
            k4_over_denom = k4_part_aq / denom_with_aq

            # Second-sphere occupancy
            KB = cfg.get("second_sphere", {}).get("KB_Minv", 0.0)
            denom_ss = 1.0 + KB * L_free
            if inp.ss_competes:
                denom_ss += inp.KI * HCO3_eff
            thetaB = (KB * L_free) / max(denom_ss, 1e-30)
            if inp.ss_active_scaled:
                thetaB *= f_active

            rows.append({
                "Zn_total_mM": Zn_mM, "L:Zn_ratio": r,
                "L_total_mM": L_tot * 1e3, "L_free_mM": L_free_mM,
                "theta_OH": inp.theta_OH, "alpha_aq_ratio": alpha_ratio,
                "f3_oh": f3_oh, "f4_raw": f4_raw, "f4_oh_eff": f4_oh_eff,
                "f2_oh": f2_oh,
                "f_active_no_aq": f_active_no_aq,
                "f_active_with_aq": f_active,
                "HCO3_eq_M": HCO3_eq, "HCO3_prod_M": HCO3_prod,
                "HCO3_eff_no_aq_M": HCO3_eff_no_aq, "HCO3_eff_M": HCO3_eff,
                "k_spec": k_spec, "k2_part": k2_part, "k3_part": k3_part,
                "k4_part_raw": k4_part_raw, "k4_part_aq": k4_part_aq,
                "k_no_aq": k_no_aq, "k_aq": k_aq, "k_inner": k_inner,
                "f_init": f_init,
                "denom_no_aq": denom_no_aq, "denom_with_aq": denom_with_aq,
                "k2_over_denom": k2_over_denom,
                "k3_over_denom": k3_over_denom,
                "k4_over_denom": k4_over_denom,
                "k_inhib_no_aq": k_inhib_no_aq,
                "k_inhib_with_aq_base": k_inhib_with_aq_base,
                "thetaB": thetaB, "f5": f[5], "f6": f[6],
            })

    full = pd.DataFrame(rows)
    agg = {
        "L_free_mM": "mean", "alpha_aq_ratio": "mean",
        "f3_oh": "mean", "f4_raw": "mean", "f4_oh_eff": "mean", "f2_oh": "mean",
        "f_active_no_aq": "mean", "f_active_with_aq": "mean",
        "HCO3_eff_no_aq_M": "mean", "HCO3_eff_M": "mean",
        "k_spec": "mean", "k2_part": "mean", "k3_part": "mean",
        "k4_part_raw": "mean", "k4_part_aq": "mean",
        "k_no_aq": "mean", "k_aq": "mean", "k_inner": "mean",
        "denom_no_aq": "mean", "denom_with_aq": "mean",
        "k2_over_denom": "mean", "k3_over_denom": "mean",
        "k4_over_denom": "mean",
        "k_inhib_no_aq": "mean", "k_inhib_with_aq_base": "mean",
        "HCO3_eq_M": "mean", "f_init": "mean", "HCO3_prod_M": "mean",
        "thetaB": "mean", "f5": "mean", "f6": "mean",
    }
    summary = full.groupby("L:Zn_ratio", as_index=False).agg(agg).rename(
        columns={"L:Zn_ratio": "L:Zn"}
    )
    summary["f_highdent_avg"] = summary["f5"] + summary["f6"]
    return full, summary, inp


# ──────────────────────────────────────────────────────────
# Post-processing
# ──────────────────────────────────────────────────────────
def apply_right_tail_damping(
    summary: pd.DataFrame, cfg: Dict
) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Apply optional tetrakis damping to the inhibited rates."""
    summary = summary.copy()
    damping_cfg = cfg.get("right_tail_damping", {})
    mode = str(damping_cfg.get("mode", "none")).lower()
    exponent = float(damping_cfg.get("m", 1.5))
    Lc_cfg = damping_cfg.get("Lc_mM", None)
    fit_points = [float(x) for x in damping_cfg.get("fit_points", [])]
    obs_map = cfg.get("observed_k", {})

    L_vals = summary["L_free_mM"].values
    ratios = summary["L:Zn"].values
    k2_over = summary["k2_over_denom"].values
    k3_over = summary["k3_over_denom"].values
    k4_over = summary["k4_over_denom"].values

    def final_with_Lc(Lc):
        factors = np.array([damping_logistic_L(L, Lc, exponent) for L in L_vals])
        return k3_over + k4_over * factors

    Lc_used: Optional[float]

    if mode == "logistic_l":
        if Lc_cfg is None and fit_points:
            def sse(Lc_trial):
                preds = final_with_Lc(Lc_trial)
                pred_map = dict(zip(ratios, preds))
                err = 0.0
                for r in fit_points:
                    if r in obs_map and r in pred_map and np.isfinite(pred_map[r]):
                        d = obs_map[r] - pred_map[r]
                        err += d * d
                return err if np.isfinite(err) else 1e30

            a, b = 20.0, 300.0
            phi = (1 + 5**0.5) / 2
            c = b - (b - a) / phi
            d = a + (b - a) / phi
            fc, fd = sse(c), sse(d)
            for _ in range(80):
                if fc < fd:
                    b, d, fd = d, c, fc
                    c = b - (b - a) / phi
                    fc = sse(c)
                else:
                    a, c, fc = c, d, fd
                    d = a + (b - a) / phi
                    fd = sse(d)
            Lc_used = (a + b) / 2.0
        else:
            Lc_used = None if Lc_cfg is None else float(Lc_cfg)
        factors = np.array(
            [damping_logistic_L(L, Lc_used, exponent) for L in L_vals]
        )
    else:
        Lc_used = None if Lc_cfg is None else float(Lc_cfg)
        factors = np.ones_like(L_vals)

    summary["damping_factor"] = factors
    summary["k_final"] = k2_over + k3_over + k4_over * factors

    info = {"mode": mode, "Lc_mM": Lc_used, "exponent": exponent}
    return summary, info


def attach_observed_metrics(summary: pd.DataFrame, cfg: Dict) -> pd.DataFrame:
    """Add observed data, correction factors, and residuals to the summary."""
    summary = summary.copy()
    obs_map = cfg.get("observed_k", {})
    se_map = cfg.get("observed_se", {})
    summary["k_obs"] = summary["L:Zn"].map(obs_map)
    summary["se_obs"] = summary["L:Zn"].map(se_map)

    def safe_ratio(num, denom):
        return num / denom.replace(0, np.nan)

    summary["corr_spec"] = safe_ratio(summary["k_obs"], summary["k_spec"])
    summary["corr_aq"] = safe_ratio(summary["k_obs"], summary["k_aq"])
    summary["corr_stage3"] = safe_ratio(
        summary["k_obs"], summary["k_inhib_with_aq_base"]
    )
    summary["corr_final"] = safe_ratio(summary["k_obs"], summary["k_final"])
    summary["resid_stage3"] = summary["k_obs"] - summary["k_inhib_with_aq_base"]
    summary["resid_final"] = summary["k_obs"] - summary["k_final"]
    return summary


def build_phi_table(summary: pd.DataFrame) -> pd.DataFrame:
    """Return correction factors by composition for stage-1 and damped models."""
    df = summary[[
        "L:Zn", "L_free_mM", "f2_oh", "f3_oh", "f4_oh_eff",
        "f_active_with_aq", "k_spec", "k_inner", "denom_with_aq",
        "damping_factor", "k_final",
    ]].copy()
    df.rename(columns={
        "f2_oh": "f_MA2_OH", "f3_oh": "f_MA3_OH", "f4_oh_eff": "f_MA4_OH",
        "f_active_with_aq": "f_active", "denom_with_aq": "denom",
        "damping_factor": "C_L",
    }, inplace=True)
    df["Phi_stage1"] = df["k_spec"] / df["k_inner"].replace(0.0, np.nan)
    df["Phi"] = df["k_final"] / df["k_inner"].replace(0.0, np.nan)
    return df


def apply_phi_to_predictions(
    ratio: float, k3_pred: List[float], phi_table: pd.DataFrame
) -> np.ndarray:
    """Scale predicted intrinsic rates by the mechanistic Phi factor."""
    phi_map = dict(zip(phi_table["L:Zn"], phi_table["Phi"]))
    if ratio not in phi_map:
        raise ValueError(f"Ratio {ratio} not present in phi table")
    return phi_map[ratio] * np.asarray(k3_pred, dtype=float)


# ──────────────────────────────────────────────────────────
# Fitting routines
# ──────────────────────────────────────────────────────────
def fit_speciation_correction(summary: pd.DataFrame) -> Dict[str, float]:
    """Fit a logistic correction Psi(L_free) to match observed rates."""
    valid = summary.dropna(subset=["k_obs", "k_inhib_with_aq_base", "L_free_mM"])
    if valid.empty:
        summary["Psi"] = np.nan
        summary["k_corrected"] = np.nan
        return {"A": 0.0, "Lc": float("nan"), "m": 1.0, "r2": float("nan")}

    L = valid["L_free_mM"].values
    obs = valid["k_obs"].values
    base = valid["k_spec"].values

    def logistic(A, Lc, m, Lval):
        return 1.0 + A / (
            1.0 + (np.maximum(Lval, 1e-12) / max(Lc, 1e-6)) ** max(m, 1e-6)
        )

    best = None
    for A in np.linspace(0.0, 25.0, 126):
        for Lc in np.linspace(2.0, 80.0, 157):
            for m in np.linspace(0.5, 3.0, 51):
                corr = logistic(A, Lc, m, L)
                pred = base * corr
                sse = float(((obs - pred) ** 2).mean())
                if not np.isfinite(sse):
                    continue
                if best is None or sse < best[0]:
                    best = (sse, A, Lc, m)

    if best is None:
        summary["Psi"] = np.nan
        summary["k_corrected"] = np.nan
        return {"A": 0.0, "Lc": float("nan"), "m": 1.0, "r2": float("nan")}

    _, A_opt, Lc_opt, m_opt = best
    corr_all = logistic(A_opt, Lc_opt, m_opt, summary["L_free_mM"].values)
    summary["Psi"] = corr_all
    summary["k_corrected"] = summary["k_spec"] * summary["Psi"]

    mask = summary["k_obs"].notna() & summary["k_corrected"].notna()
    if mask.sum() >= 2:
        obs_sel = summary.loc[mask, "k_obs"]
        pred_sel = summary.loc[mask, "k_corrected"]
        ss_res = float(((obs_sel - pred_sel) ** 2).sum())
        ss_tot = float(((obs_sel - obs_sel.mean()) ** 2).sum())
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    else:
        r2 = float("nan")

    return {"A": A_opt, "Lc": Lc_opt, "m": m_opt, "r2": r2}


def fit_KI_from_points(cfg: Dict) -> float:
    """Fit KI by minimizing SSE on chosen right-hand ratios."""
    fit_points = [float(x) for x in cfg.get("KI_fit_points", [])]
    if not fit_points:
        return float(cfg.get("KI_Minv", 250.0))
    bounds = [float(x) for x in cfg.get("KI_bounds", [50.0, 1000.0])]
    K_lo, K_hi = min(bounds), max(bounds)
    obs = cfg.get("observed_k", {})

    def sse(KI_trial):
        _, summary, _ = compute_rows(cfg, KI_trial)
        summary = attach_observed_metrics(summary, cfg)
        pred_map = dict(
            zip(summary["L:Zn"].values, summary["k_inhib_with_aq_base"].values)
        )
        s = 0.0
        for r in fit_points:
            if r in obs and r in pred_map:
                d = obs[r] - pred_map[r]
                s += d * d
        return s if np.isfinite(s) else 1e30

    phi = (1 + 5**0.5) / 2
    a, b = K_lo, K_hi
    c = b - (b - a) / phi
    d = a + (b - a) / phi
    fc, fd = sse(c), sse(d)
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - (b - a) / phi
            fc = sse(c)
        else:
            a, c, fc = c, d, fd
            d = a + (b - a) / phi
            fd = sse(d)
    return (a + b) / 2.0
