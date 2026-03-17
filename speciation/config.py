"""Model configuration, thermodynamic constants, and input processing."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np

# ──────────────────────────────────────────────────────────
# Default configuration (Appleton & Sarkar 1974, 0.16 M KNO3, 25 °C)
# ──────────────────────────────────────────────────────────
DEFAULT_CONFIG: Dict = {
    # Stepwise log K (base-10) for M + nA <-> MA_n, n = 1..6
    "logK_stepwise": [2.380, 2.544, 1.676, 2.614, 0.791, 1.042],

    # Ligand acid-base: LH+ <-> L + H+
    "pKa_LH": 7.209,

    # Metal-bound water acidity (tri/tetra-imidazole field)
    "pKa_M_OH2": 9.12,

    # Hydrolyzed tetrakis cumulative constants (Appleton & Sarkar, Table 2)
    "beta_MH1A4_mode": "fixed",          # "fixed" | "calibrate_parity"
    "log_beta_MH1A4_fixed": 0.157,
    "log_beta_MH2A4": -10.615,

    # Parity calibration target (used only if beta_MH1A4_mode == "calibrate_parity")
    "parity": {"pH": 9.00, "target_ratio_w8_over_w5": 1.0},

    # System conditions
    "pH": 9.00,
    "ratios_L_to_Zn": [3, 4, 10, 15, 25, 37.5, 50, 75, 100, 175, 250],
    "Zn_totals_mM": [1.00, 0.50, 0.25],

    # Kinetics (inner-sphere microstate rates, M^-1 s^-1)
    "k_MA3_OH": 511.0,
    "k_MA4_OH": 1494.0,
    "k_MA2_OH": 32.0,

    # Buffer and product inhibition
    "use_buffer_carbonate": True,
    "buffer_total_M": 0.05,
    "buffer_pKa": 9.20,
    "carb_pK1": 6.35,
    "carb_pK2": 10.33,

    "initial_rate_inhibitor": {
        "use": False,
        "t_obs_s": 0.02,
        "KI_Minv": 0.0,
        "CO2_sat_M": 0.0338,
    },

    # Aquation competition on tetrakis
    "aquation": {
        "enable": False,
        "L_ref_mM": 140.0,
        "penalty_only": False,
    },

    # Second-sphere general-base assist
    "second_sphere": {
        "enable": False,
        "KB_Minv": 500.0,
        "sigma": None,
        "calibrate_at_ratio": 15,
        "assist_competes_with_HCO3": True,
        "assist_active_scaled": True,
        "assist_on": "both",
    },

    # Right-tail correction (legacy)
    "tail_correction": {
        "mode": "none",
        "exponent": 1.5,
        "Lc_mM": None,
        "calibrate_at_ratio": 250,
    },

    # Right-tail damping (active)
    "right_tail_damping": {
        "mode": "logistic_L",
        "Lc_mM": None,
        "m": 1.5,
        "fit_points": [100, 175, 250],
        "K_comp": 0.05,
    },

    "make_phi_table": True,

    # Observed data (for overlays and calibrations)
    "observed_k": {
        3: 33.1, 4: 78.7, 10: 368.7, 15: 852.2, 25: 789.0,
        37.5: 594.3, 50: 554.6, 75: 206.3, 100: 247.2, 175: 107.0, 250: 65.4,
    },
    "observed_se": {
        3: 19.0, 4: 19.2, 10: 16.0, 15: 49.8, 25: 47.0,
        37.5: 54.9, 50: 44.5, 75: 42.0, 100: 36.6, 175: 33.1, 250: 50.9,
    },

    # Output
    "output_dir": "outputs",
    "output_prefix": "",

    # Numerical options
    "bisection_tol_abs": 1e-15,
    "bisection_max_iter": 300,

    # Plotting
    "make_plots": True,
}


# ──────────────────────────────────────────────────────────
# Derived-constant helpers
# ──────────────────────────────────────────────────────────
def cumulative_betas(logK: List[float]) -> np.ndarray:
    """Cumulative beta_{1,0,n} from stepwise log K values (n = 1..6)."""
    return np.cumprod(10 ** np.array(logK, dtype=float))


def calibrate_logbeta_MH1A4(
    log_beta4: float, pH_cal: float, target_ratio: float
) -> float:
    """
    Parity calibration: set log beta(MH-1A4) so that the ratio
    w8/w5 = target_ratio at the specified pH.
    """
    logH = -pH_cal
    return log_beta4 + logH + math.log10(target_ratio)


# ──────────────────────────────────────────────────────────
# Ionic-strength correction (Davies equation, 25 °C)
# ──────────────────────────────────────────────────────────
def davies_log_gamma(z: int, I: float, A: float = 0.509) -> float:
    """log10(gamma_i) via the Davies equation at ionic strength I and charge z."""
    if I <= 0:
        return 0.0
    sqrtI = math.sqrt(I)
    return -A * (z * z) * (sqrtI / (1.0 + sqrtI) - 0.3 * I)


def adjust_hydrolysis_betas(
    log_beta_MH1A4: float,
    log_beta_MH2A4: float,
    I_ref: float,
    I_new: float,
) -> tuple[float, float]:
    """
    Adjust cumulative hydrolysis constants from I_ref to I_new.

    Stepwise K1-K6 are unaffected (neutral ligand, so activity corrections cancel).
    """
    lg_M_ref = davies_log_gamma(+2, I_ref)
    lg_M_new = davies_log_gamma(+2, I_new)
    lg_H_ref = davies_log_gamma(+1, I_ref)
    lg_H_new = davies_log_gamma(+1, I_new)

    # MH-1A4 (z = +1)
    lg_p1_ref = davies_log_gamma(+1, I_ref)
    lg_p1_new = davies_log_gamma(+1, I_new)
    delta1 = ((lg_p1_new - lg_M_new) + lg_H_new) - (
        (lg_p1_ref - lg_M_ref) + lg_H_ref
    )

    # MH-2A4 (z = 0)
    lg_p2_ref = davies_log_gamma(0, I_ref)
    lg_p2_new = davies_log_gamma(0, I_new)
    delta2 = ((lg_p2_new - lg_M_new) + 2.0 * lg_H_new) - (
        (lg_p2_ref - lg_M_ref) + 2.0 * lg_H_ref
    )

    return log_beta_MH1A4 + delta1, log_beta_MH2A4 + delta2


# ──────────────────────────────────────────────────────────
# Processed model inputs
# ──────────────────────────────────────────────────────────
@dataclass
class Inputs:
    """All derived quantities needed by the speciation and kinetics routines."""

    pH: float
    H: float
    logK_stepwise: List[float]
    beta_bind: np.ndarray
    log_beta_MH1A3: float
    log_beta_MH1A4: float
    log_beta_MH2A4: float
    beta_MH1A3: float
    beta_MH1A4: float
    beta_MH2A4: float
    pKa_LH: float
    pKa_M_OH2: float
    theta_OH: float
    k_MA3_OH: float
    k_MA4_OH: float
    k_MA2_OH: float
    S: float
    kappa_HCO3: float
    HCO3_M: float
    inhibition_mode: str
    gamma_feedback: float
    tol: float
    max_iter: int
    KI: float
    HCO3_bulk_M: float
    use_initial_rate: bool
    t_obs_s: float
    CO2_sat_M: float
    use_buffer_carbonate: bool
    buffer_total_M: float
    buffer_pKa: float
    carb_pK1: float
    carb_pK2: float
    aquation_enable: bool
    L_ref_mM: float
    aquation_penalty_only: bool
    ss_enable: bool
    KB: float
    sigma: Optional[float]
    ss_calib_ratio: float
    ss_competes: bool
    ss_active_scaled: bool
    ss_on: str
    tail_mode: str
    tail_exponent: float
    tail_Lc_mM: Optional[float]
    tail_calib_ratio: float


def build_inputs(cfg: Dict, KI_override: Optional[float] = None) -> Inputs:
    """Process a CONFIG dictionary into a fully resolved Inputs object."""
    pH = float(cfg["pH"])
    H = 10.0 ** (-pH)
    beta_bind = cumulative_betas(cfg["logK_stepwise"])

    log_beta4 = sum(cfg["logK_stepwise"][:4])
    mode = cfg["beta_MH1A4_mode"]
    if mode == "fixed":
        log_beta_MH1A4 = float(cfg["log_beta_MH1A4_fixed"])
    elif mode == "calibrate_parity":
        pH_cal = float(cfg["parity"]["pH"])
        target_ratio = float(cfg["parity"]["target_ratio_w8_over_w5"])
        log_beta_MH1A4 = calibrate_logbeta_MH1A4(log_beta4, pH_cal, target_ratio)
    else:
        raise ValueError("beta_MH1A4_mode must be 'fixed' or 'calibrate_parity'.")

    log_beta_MH2A4 = float(cfg["log_beta_MH2A4"])

    # Apply ionic-strength correction if enabled
    is_cfg = cfg.get("ionic_strength", {})
    if is_cfg.get("enable", False):
        I_ref = float(is_cfg["I_ref"])
        I_exp = float(is_cfg["I_exp"])
        log_beta_MH1A4, log_beta_MH2A4 = adjust_hydrolysis_betas(
            log_beta_MH1A4, log_beta_MH2A4, I_ref, I_exp
        )

    # Derive log beta(MH-1A3) = log beta(MA3) - pKa
    log_beta_MA3 = sum(cfg["logK_stepwise"][:3])
    pKa_M_OH2 = float(cfg["pKa_M_OH2"])
    log_beta_MH1A3 = log_beta_MA3 - pKa_M_OH2

    beta_MH1A3 = 10.0 ** log_beta_MH1A3
    beta_MH1A4 = 10.0 ** log_beta_MH1A4
    beta_MH2A4 = 10.0 ** log_beta_MH2A4

    pKa_LH = float(cfg["pKa_LH"])
    theta_OH = 10.0 ** (pH - pKa_M_OH2) / (1.0 + 10.0 ** (pH - pKa_M_OH2))

    k_MA3_OH = float(cfg["k_MA3_OH"])
    k_MA4_OH = float(cfg["k_MA4_OH"])
    k_MA2_OH = float(cfg.get("k_MA2_OH", 0.0))

    S = float(cfg.get("second_sphere_scale_S", 1.0))
    kappa = float(cfg.get("kappa_HCO3_Minv", 0.0))
    HCO3_M = float(cfg.get("HCO3_M", 0.0))
    inhibition_mode = str(cfg.get("inhibition_mode", "bulk_product")).lower()
    gamma_feedback = float(cfg.get("gamma_feedback", 0.0))

    # Buffer / inhibitor constants
    use_buffer_carbonate = bool(cfg.get("use_buffer_carbonate", True))
    buffer_total_M = float(cfg.get("buffer_total_M", 0.05))
    buffer_pKa = float(cfg.get("buffer_pKa", 9.20))
    carb_pK1 = float(cfg.get("carb_pK1", 6.35))
    carb_pK2 = float(cfg.get("carb_pK2", 10.33))
    inhibitor_cfg = cfg.get("initial_rate_inhibitor", {})
    use_initial_rate = bool(inhibitor_cfg.get("use", True))
    t_obs_s = float(inhibitor_cfg.get("t_obs_s", cfg.get("t_obs_s", 0.02)))
    CO2_sat_M = float(
        inhibitor_cfg.get("CO2_sat_M", cfg.get("CO2_sat_M", 0.0338))
    )

    if KI_override is not None:
        KI = float(KI_override)
    else:
        KI = float(inhibitor_cfg.get("KI_Minv", cfg.get("KI_Minv", 200.0)))

    if use_buffer_carbonate:
        HCO3_bulk_M = _compute_hco3_from_buffer(
            pH, buffer_total_M, buffer_pKa, carb_pK1, carb_pK2
        )
    else:
        HCO3_bulk_M = float(cfg.get("HCO3_M", 0.0))

    # Second-sphere config
    ss_cfg = cfg.get("second_sphere", {})
    ss_enable = bool(ss_cfg.get("enable", False))
    KB = float(ss_cfg.get("KB_Minv", 500.0))
    sigma = ss_cfg.get("sigma", None)
    sigma = None if sigma is None else float(sigma)
    ss_calib_ratio = float(ss_cfg.get("calibrate_at_ratio", 15))
    ss_competes = bool(ss_cfg.get("assist_competes_with_HCO3", True))
    ss_active_scaled = bool(ss_cfg.get("assist_active_scaled", True))
    ss_on = str(ss_cfg.get("assist_on", "both")).lower()

    # Aquation
    aq_cfg = cfg.get("aquation", {})
    aquation_enable = bool(aq_cfg.get("enable", True))
    L_ref_mM = float(aq_cfg.get("L_ref_mM", 75.0))
    aquation_penalty_only = bool(aq_cfg.get("penalty_only", False))

    # Tail correction
    tail_cfg = cfg.get("tail_correction", {})
    tail_mode = str(tail_cfg.get("mode", "none")).lower()
    tail_exponent = float(tail_cfg.get("exponent", 1.5))
    tail_Lc_mM = tail_cfg.get("Lc_mM", None)
    tail_Lc_mM = None if tail_Lc_mM is None else float(tail_Lc_mM)
    tail_calib_ratio = float(tail_cfg.get("calibrate_at_ratio", 250))

    tol = float(cfg["bisection_tol_abs"])
    max_iter = int(cfg["bisection_max_iter"])

    return Inputs(
        pH, H, cfg["logK_stepwise"], beta_bind,
        log_beta_MH1A3, log_beta_MH1A4, log_beta_MH2A4,
        beta_MH1A3, beta_MH1A4, beta_MH2A4,
        pKa_LH, pKa_M_OH2, theta_OH,
        k_MA3_OH, k_MA4_OH, k_MA2_OH,
        S, kappa, HCO3_M, inhibition_mode, gamma_feedback, tol, max_iter,
        KI, HCO3_bulk_M, use_initial_rate, t_obs_s, CO2_sat_M,
        use_buffer_carbonate, buffer_total_M, buffer_pKa, carb_pK1, carb_pK2,
        aquation_enable, L_ref_mM, aquation_penalty_only,
        ss_enable, KB, sigma, ss_calib_ratio, ss_competes, ss_active_scaled, ss_on,
        tail_mode, tail_exponent, tail_Lc_mM, tail_calib_ratio,
    )


def _compute_hco3_from_buffer(
    pH: float,
    buffer_total_M: float,
    buffer_pKa: float,
    pK1: float,
    pK2: float,
) -> float:
    """Derive equilibrium [HCO3-] from buffer alkalinity and carbonate equilibria."""
    H = 10.0 ** (-pH)
    K1, K2 = 10.0 ** (-pK1), 10.0 ** (-pK2)
    alpha_base = 10.0 ** (pH - buffer_pKa) / (1.0 + 10.0 ** (pH - buffer_pKa))
    Alk = buffer_total_M * alpha_base
    den = 1.0 + K1 / H + (K1 * K2) / (H**2)
    alpha1 = (K1 / H) / den
    alpha2 = (K1 * K2) / (H**2) / den
    CT = Alk / max(alpha1 + 2.0 * alpha2, 1e-30)
    return alpha1 * CT
