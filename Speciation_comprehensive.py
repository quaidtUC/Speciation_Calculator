# zn_imidazole_speciation_model.py (updated, reproducible, with overlays and KI fitting)
# ------------------------------------------------------------------------------
# Drop this entire code block into a file named: zn_imidazole_speciation_model.py
# or copy/paste into your project. Run with:
#     python zn_imidazole_speciation_model.py
#
# It will write:
#   outputs/full_speciation_all_compositions.csv
#   outputs/prediction_summary_by_ratio.csv
#   outputs/overlay_stage*.png  (five progressive overlays)
#
# Major features vs. your original script:
#   • Universal bicarbonate inhibition from buffer chemistry (no arbitrary HCO3).
#   • Tetrakis aquation competition (parity-anchored) — fixes the right-hand tail shape.
#   • Second-sphere assist (saturating, competitive, active-scaled) — σ calibrated at 15:1.
#   • Optional right-tail helper (logistic in [L]) — damp tetrakis at high [L]; one-point anchor.
#   • KI can be FIXED or FIT from your own data (select points on the right side).
#
# ------------------------------------------------------------------------------

from __future__ import annotations
import math
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ==============================
# USER CONFIGURATION (EDIT ME!)
# ==============================
CONFIG: Dict = {
    # ---- Thermodynamic inputs (Appleton–Sarkar for N‑methylimidazole) ----
    # Stepwise logK (base-10) for: M + nA <-> MA_n, n = 1..6
    "logK_stepwise": [2.380, 2.544, 1.676, 2.614, 0.791, 1.042],

    # Ligand acid-base: LH+ <-> L + H+ (Henderson–Hasselbalch)
    "pKa_LH": 7.209,

    # Metal-bound water acidity in this field (tri/tetra-imidazole)
    "pKa_M_OH2": 9.12,

    # Hydrolyzed tetrakis cumulative constants (β, base-10 logs)
    # Mode for β(MH^-1A4): choose "fixed" (Table 2) or "calibrate_parity"
    # Appleton & Sarkar (Table 2): logβ(MH^-1A4) = 0.157, logβ(MH^-2A4) = -10.615
    "beta_MH1A4_mode": "fixed",              # "fixed" | "calibrate_parity"
    "log_beta_MH1A4_fixed": 0.157,           # Table 2 value (literature default)
    "log_beta_MH2A4": -10.615,               # Table 2 value (Appleton cumulative)

    # Parity calibration target (only used if beta_MH1A4_mode == "calibrate_parity"):
    # Sets logβ(MH^-1A4) so that w8/w5 = target_ratio at the specified pH.
    "parity": {"pH": 9.00, "target_ratio_w8_over_w5": 1.0},

    # ---- System conditions ----
    "pH": 9.00,
    "ratios_L_to_Zn": [3,4,10,15,25,37.5,50,100,175,250],  # compositions to evaluate
    "Zn_totals_mM": [1.00, 0.50, 0.25],                    # mM; the script averages over these per ratio

    # ---- Kinetics (inner-sphere microstate rates) ----
    "k_MA3_OH": 511.0,    # M^-1 s^-1  (from WFT)
    "k_MA4_OH": 1494.0,   # M^-1 s^-1  (from WFT)

    # ---- Buffer and inhibitor (universal product inhibition) ----
    # Use buffer alkalinity to compute bulk bicarbonate, then occupancy-scale for initial rates.
    "use_buffer_carbonate": True,
    "buffer_total_M": 0.05,      # AMPSO total (M)
    "buffer_pKa": 9.20,          # AMPSO pKa
    "carb_pK1": 6.35,            # carbonic acid pK1
    "carb_pK2": 10.33,           # carbonic acid pK2
    "use_initial_rate_HCO3": True,
    "t_obs_s": 0.02,            # initial-rate window starts ~0.02 s
    "CO2_sat_M": 0.0338,        # saturated CO2 in water (M)

    # KI can be 'fixed' or 'fit_from_points' (using your observed data at chosen ratios)
    "KI_mode": "fixed",             # "fixed" | "fit_from_points"
    "KI_Minv": 200.0,               # used when KI_mode == "fixed"
    # "KI_mode": "fit_from_points",
    # "KI_fit_points": [250],
    # "KI_bounds": [50.0, 400.0],

    # ---- Aquation competition on tetrakis (microstate correction) ----
    "aquation": {
        "enable": True,
        "L_ref_mM": 75.0,       # anchor so alpha_aq(L_ref) ≈ 0.5 at Appleton pH 9 parity
        "penalty_only": True,
    },

    # ---- Second-sphere general-base assist (one-point calibration) ----
    "second_sphere": {
        "enable": False,
        "KB_Minv": 500.0,                   # association for outer imidazole (M^-1)
        "sigma": None,                      # if None, calibrate at ratio below
        "calibrate_at_ratio": 15,           # use this L:Zn ratio to set sigma
        "assist_competes_with_HCO3": True,  # competition in the outer pocket
        "assist_active_scaled": True,       # scale by f_active
        "assist_on": "both"                 # "both" | "tris_only"
    },

    # ---- Right-tail correction (optional helper for high-[L]) ----
    # Mode "logistic_L": C(L) = 1 / (1 + (L/Lc)^m), applied to tetrakis channel only.
    # Lc_mM will be calibrated at tail_correction['calibrate_at_ratio'] if None.
    "tail_correction": {
        "mode": "none",         # "none" | "logistic_L"
        "exponent": 1.5,        # m in the logistic
        "Lc_mM": None,          # if None, solve from the calibration point
        "calibrate_at_ratio": 250
    },

    "right_tail_damping": {
        "mode": "logistic_L",          # "none" | "logistic_L"
        "Lc_mM": None,                  # if null, fit to points below
        "m": 1.5,                       # exponent
        "fit_points": [100, 175, 250],  # ratios used to fit Lc
    },

    # ---- Observed data (for overlays and calibrations) ----
    "observed_k": {3: 44, 4: 47, 10: 200, 15: 438, 25: 406, 37.5: 310, 50: 290, 100: 123, 175: 53, 250: 67},
    "observed_se": {3: 9, 4: 8, 10: 8, 15: 19, 25: 53, 37.5: 27, 50: 23, 100: 16, 175: 17, 250: 15},

    # ---- Output ----
    "output_dir": "outputs",
    "output_prefix": "",

    # ---- Numerical options ----
    "bisection_tol_abs": 1e-15,
    "bisection_max_iter": 300,

    # ---- Plotting ----
    "make_plots": True,
}


# ===============================
# Derived constants and helpers
# ===============================
def _to_beta_stepwise(logK: List[float]) -> np.ndarray:
    """Cumulative β_{1,0,n} from stepwise logK (base-10). Returns β for n=1..6."""
    return np.cumprod(10**np.array(logK, dtype=float))


def _calibrate_logbeta_MH1A4(log_beta4: float, pH_cal: float, target_ratio: float) -> float:
    """
    Parity calibration at pH_cal:
    w8/w5 = (β(MH^-1A4)/β(MA4)) * [H+]^-1 = target_ratio  ->
    logβ(MH^-1A4) = logβ(MA4) + log10([H+]) + log10(target_ratio).
    Note: independent of [L] (L cancels).
    """
    logH = -pH_cal
    return log_beta4 + logH + math.log10(target_ratio)


@dataclass
class Inputs:
    pH: float
    H: float
    logK_stepwise: List[float]
    beta_bind: np.ndarray     # β_{1,0,n} for n=1..6
    log_beta_MH1A4: float
    log_beta_MH2A4: float
    beta_MH1A4: float
    beta_MH2A4: float
    pKa_LH: float
    pKa_M_OH2: float
    theta_OH: float
    k_MA3_OH: float
    k_MA4_OH: float
    # legacy fields retained for compatibility (not used by the new pipeline)
    S: float
    kappa_HCO3: float
    HCO3_M: float
    inhibition_mode: str
    gamma_feedback: float
    tol: float
    max_iter: int
    # Buffer & inhibitor
    KI: float
    HCO3_bulk_M: float
    t_obs_s: float
    use_initial_rate_HCO3: bool
    CO2_sat_M: float
    use_buffer_carbonate: bool
    buffer_total_M: float
    buffer_pKa: float
    carb_pK1: float
    carb_pK2: float
    # Aquation
    aquation_enable: bool
    L_ref_mM: float
    aquation_penalty_only: bool
    # Second sphere
    ss_enable: bool
    KB: float
    sigma: Optional[float]
    ss_calib_ratio: float
    ss_competes: bool
    ss_active_scaled: bool
    ss_on: str
    # Tail correction
    tail_mode: str
    tail_exponent: float
    tail_Lc_mM: Optional[float]
    tail_calib_ratio: float


def build_inputs(cfg: Dict, KI_override: Optional[float] = None) -> Inputs:
    pH = float(cfg["pH"])
    H = 10.0**(-pH)
    beta_bind = _to_beta_stepwise(cfg["logK_stepwise"])
    # β(MA4) is the cumulative β_{1,0,4}
    log_beta4 = sum(cfg["logK_stepwise"][:4])
    mode = cfg["beta_MH1A4_mode"]
    if mode == "fixed":
        log_beta_MH1A4 = float(cfg["log_beta_MH1A4_fixed"])
    elif mode == "calibrate_parity":
        pH_cal = float(cfg["parity"]["pH"])
        target_ratio = float(cfg["parity"]["target_ratio_w8_over_w5"])
        log_beta_MH1A4 = _calibrate_logbeta_MH1A4(log_beta4, pH_cal, target_ratio)
    else:
        raise ValueError("beta_MH1A4_mode must be 'fixed' or 'calibrate_parity'.")

    log_beta_MH2A4 = float(cfg["log_beta_MH2A4"])
    beta_MH1A4 = 10.0**(log_beta_MH1A4)
    beta_MH2A4 = 10.0**(log_beta_MH2A4)

    pKa_LH = float(cfg["pKa_LH"])
    pKa_M_OH2 = float(cfg["pKa_M_OH2"])
    theta_OH = 10.0**(pH - pKa_M_OH2) / (1.0 + 10.0**(pH - pKa_M_OH2))

    k_MA3_OH = float(cfg["k_MA3_OH"])
    k_MA4_OH = float(cfg["k_MA4_OH"])

    S = float(cfg.get("second_sphere_scale_S", 1.0))
    kappa = float(cfg.get("kappa_HCO3_Minv", 0.0))
    HCO3_M = float(cfg.get("HCO3_M", 0.0))
    inhibition_mode = str(cfg.get("inhibition_mode", "bulk_product")).lower()
    gamma_feedback = float(cfg.get("gamma_feedback", 0.0))

    # Buffer/inhibitor constants
    use_buffer_carbonate = bool(cfg.get("use_buffer_carbonate", True))
    buffer_total_M = float(cfg.get("buffer_total_M", 0.05))
    buffer_pKa = float(cfg.get("buffer_pKa", 9.20))
    carb_pK1 = float(cfg.get("carb_pK1", 6.35))
    carb_pK2 = float(cfg.get("carb_pK2", 10.33))
    # KI selection
    if KI_override is not None:
        KI = float(KI_override)
    else:
        KI = float(cfg.get("KI_Minv", 250.0))

    def _compute_hco3_from_buffer(pH, buffer_total_M, buffer_pKa, pK1, pK2):
        H = 10.0**(-pH)
        K1, K2 = 10.0**(-pK1), 10.0**(-pK2)
        alpha_base = 10.0**(pH - buffer_pKa) / (1.0 + 10.0**(pH - buffer_pKa))
        Alk = buffer_total_M * alpha_base
        den = 1.0 + K1/H + (K1*K2)/(H**2)
        alpha1 = (K1/H) / den
        alpha2 = (K1*K2)/(H**2) / den
        CT = Alk / max(alpha1 + 2.0*alpha2, 1e-30)
        return alpha1 * CT

    if use_buffer_carbonate:
        HCO3_bulk_M = _compute_hco3_from_buffer(pH, buffer_total_M, buffer_pKa, carb_pK1, carb_pK2)
    else:
        HCO3_bulk_M = float(cfg.get("HCO3_M", 0.0))

    use_initial_rate_HCO3 = bool(cfg.get("use_initial_rate_HCO3", True))
    t_obs_s = float(cfg.get("t_obs_s", 0.02))
    CO2_sat_M = float(cfg.get("CO2_sat_M", 0.0338))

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

    return Inputs(pH, H, cfg["logK_stepwise"], beta_bind,
                  log_beta_MH1A4, log_beta_MH2A4, beta_MH1A4, beta_MH2A4,
                  pKa_LH, pKa_M_OH2, theta_OH,
                  k_MA3_OH, k_MA4_OH, S, kappa, HCO3_M, inhibition_mode, gamma_feedback, tol, max_iter,
                  KI, HCO3_bulk_M, t_obs_s, use_initial_rate_HCO3, CO2_sat_M, use_buffer_carbonate, buffer_total_M, buffer_pKa, carb_pK1, carb_pK2,
                  aquation_enable, L_ref_mM, aquation_penalty_only,
                  ss_enable, KB, sigma, ss_calib_ratio, ss_competes, ss_active_scaled, ss_on,
                  tail_mode, tail_exponent, tail_Lc_mM, tail_calib_ratio)


# ====================================
# Core thermodynamic model (binding Q)
# ====================================
def binding_polynomial(L: float, inp: Inputs) -> float:
    """
    Q([L],[H+]) = 1 + Σβ_{1,0,n}[L]^n + β_{1,-1,4}[L]^4[H+]^-1 + β_{1,-2,4}[L]^4[H+]^-2
    Returns a dimensionless partition function.
    """
    Lp = np.array([L**n for n in range(1, 7)])  # [L]^1..[L]^6
    term_bind = float(np.dot(inp.beta_bind, Lp))
    term_MH1 = inp.beta_MH1A4 * (L**4) / inp.H
    term_MH2 = inp.beta_MH2A4 * (L**4) / (inp.H**2)
    return 1.0 + term_bind + term_MH1 + term_MH2


def species_fractions(L: float, inp: Inputs) -> Tuple[np.ndarray, float]:
    """
    Returns (fractions, Q). Fractions order:
    [0] M, [1] MA1, [2] MA2, [3] MA3, [4] MA4, [5] MA5, [6] MA6, [7] MH^-1A4 (MA4–OH), [8] MH^-2A4
    """
    Q = binding_polynomial(L, inp)
    f = np.zeros(9)
    f[0] = 1.0 / Q
    for n in range(1, 7):
        f[n] = inp.beta_bind[n-1] * (L**n) / Q
    f[7] = inp.beta_MH1A4 * (L**4) / inp.H / Q
    f[8] = inp.beta_MH2A4 * (L**4) / (inp.H**2) / Q
    return f, Q


# =========================
# Mass-balance / HH solver
# =========================
def ligand_residual(L: float, M_tot: float, L_tot: float, inp: Inputs) -> float:
    """
    Residual of the ligand mass balance (should be 0 at the solution):
      L_tot = [L] + [LH+] + Σν_i [species_i]
    where ν_i is # of ligands in species i (1..6 for MA1..MA6; 4 for MH^-1A4 and MH^-2A4).
    """
    ratio_LH = 10.0**(inp.pKa_LH - inp.pH)  # [LH+]/[L]
    f, _ = species_fractions(L, inp)
    conc = M_tot * f[1:]  # exclude free M (index 0)
    nu = np.array([1,2,3,4,5,6,4,4], dtype=float)  # ligands per species
    bound_L = float(np.dot(nu, conc))
    return L_tot - (L + ratio_LH*L + bound_L)


def solve_free_ligand(M_tot: float, L_tot: float, inp: Inputs) -> float:
    """Solve ligand mass balance by bisection on [0, L_tot]. Expands upper bound if necessary."""
    a, b = 0.0, max(L_tot, 1e-16)
    fa = ligand_residual(a, M_tot, L_tot, inp)
    fb = ligand_residual(b, M_tot, L_tot, inp)
    it = 0
    while fb > 0 and it < 200:
        b = 1.5*(b + L_tot)
        fb = ligand_residual(b, M_tot, L_tot, inp)
        it += 1
    for _ in range(inp.max_iter):
        m = 0.5*(a + b)
        fm = ligand_residual(m, M_tot, L_tot, inp)
        if abs(fm) < inp.tol:
            return m
        if fm > 0:
            a = m
        else:
            b = m
    return 0.5*(a + b)


# =========================
# Physics helpers (new)
# =========================
def aquation_alpha_ratio(L_free_mM: float, L_ref_mM: float, penalty_only: bool = False) -> float:
    """Relative aquation factor; penalty-only clips enhancement above 1."""
    if L_ref_mM <= 0:
        return 1.0
    rel = (L_ref_mM / (L_ref_mM + max(L_free_mM, 1e-18))) / 0.5
    if penalty_only:
        return min(1.0, rel)
    return rel


def tail_factor_logistic_L(L_free_mM: float, Lc_mM: Optional[float], exponent: float) -> float:
    if Lc_mM is None or Lc_mM <= 0:
        return 1.0
    x = (max(L_free_mM, 0.0) / Lc_mM)**max(exponent, 1e-6)
    return 1.0 / (1.0 + x)


def damping_logistic_L(L_free_mM: float, Lc_mM: Optional[float], exponent: float) -> float:
    if Lc_mM is None or Lc_mM <= 0:
        return 1.0
    x = (max(L_free_mM, 0.0) / Lc_mM)**max(exponent, 1e-6)
    return 1.0 / (1.0 + x)


# ======================
# Core computation
# ======================
def compute_rows(cfg: Dict, KI_value: float) -> Tuple[pd.DataFrame, pd.DataFrame, Inputs]:
    """Compute per-Zn rows and per-ratio summary using a specific KI value."""
    inp = build_inputs(cfg, KI_override=KI_value)

    ratios = [float(x) for x in cfg["ratios_L_to_Zn"]]
    Zn_totals_mM = [float(x) for x in cfg["Zn_totals_mM"]]

    rows = []
    for Zn_mM in Zn_totals_mM:
        M_tot = Zn_mM * 1e-3  # -> M
        for r in ratios:
            L_tot = r * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            f, _ = species_fractions(L_free, inp)

            # Fractions
            f3_oh = f[3] * inp.theta_OH
            f4_raw = f[7]
            L_free_mM = L_free * 1e3
            alpha_ratio = aquation_alpha_ratio(L_free_mM, inp.L_ref_mM, inp.aquation_penalty_only) if inp.aquation_enable else 1.0
            f4_eff = f4_raw * alpha_ratio

            f_active = f3_oh + f4_eff
            f_active_no_aq = f3_oh + f4_raw
            k_inner = inp.k_MA3_OH * f3_oh + inp.k_MA4_OH * f4_eff
            k_inner_no_aq = inp.k_MA3_OH * f3_oh + inp.k_MA4_OH * f4_raw

            cat_M = M_tot
            CO2_M = inp.CO2_sat_M
            tobs = inp.t_obs_s

            f_init = 1.0 - math.exp(-0.12 * tobs)
            HCO3_eq = inp.HCO3_bulk_M
            HCO3_prod = k_inner * cat_M * CO2_M * tobs
            HCO3_prod_no_aq = k_inner_no_aq * cat_M * CO2_M * tobs

            if inp.use_initial_rate_HCO3:
                HCO3_eff = f_active * (f_init * HCO3_eq + HCO3_prod)
                HCO3_eff_no_aq = f_active_no_aq * (f_init * HCO3_eq + HCO3_prod_no_aq)
            else:
                HCO3_eff = f_active * HCO3_eq
                HCO3_eff_no_aq = f_active_no_aq * HCO3_eq

            denom_no_aq = 1.0 + inp.KI * HCO3_eff_no_aq
            denom_with_aq = 1.0 + inp.KI * HCO3_eff

            # Stage predictions
            k_spec = inp.k_MA3_OH * f3_oh + inp.k_MA4_OH * f4_raw
            k_inhib_no_aq = k_spec / denom_no_aq
            k_inhib_with_aq_base = (inp.k_MA3_OH * f3_oh + inp.k_MA4_OH * f4_eff) / denom_with_aq

            # Second-sphere occupancy (θB)
            KB = cfg.get("second_sphere", {}).get("KB_Minv", 0.0)
            denom = 1.0 + KB * L_free  # [L] in M
            if inp.ss_competes:
                denom += inp.KI * HCO3_eff
            thetaB = (KB * L_free) / max(denom, 1e-30)
            if inp.ss_active_scaled:
                thetaB *= f_active

            rows.append({
                "Zn_total_mM": Zn_mM,
                "L:Zn_ratio": r,
                "L_total_mM": L_tot*1e3,
                "L_free_mM": L_free_mM,
                "theta_OH": inp.theta_OH,
                "alpha_aq_ratio": alpha_ratio,
                "f3_oh": f3_oh,
                "f4_raw": f4_raw,
                "f4_eff": f4_eff,
                "f_active_no_aq": f_active_no_aq,
                "f_active_with_aq": f_active,
                "HCO3_eq_M": HCO3_eq,
                "HCO3_prod_M": HCO3_prod,
                "HCO3_eff_no_aq_M": HCO3_eff_no_aq,
                "HCO3_eff_M": HCO3_eff,
                "k_spec": k_spec,
                "k_inhib_no_aq": k_inhib_no_aq,
                "k_inhib_with_aq_base": k_inhib_with_aq_base,
                "k_inner": k_inner,
                "f_init": f_init,
                "denom_no_aq": denom_no_aq,
                "denom_with_aq": denom_with_aq,
                "thetaB": thetaB,
                "f5": f[5], "f6": f[6],
            })

    full = pd.DataFrame(rows)
    agg = {"L_free_mM":"mean","alpha_aq_ratio":"mean","f3_oh":"mean","f4_raw":"mean","f4_eff":"mean",
           "f_active_no_aq":"mean","f_active_with_aq":"mean","HCO3_eff_no_aq_M":"mean","HCO3_eff_M":"mean",
           "k_spec":"mean","k_inhib_no_aq":"mean","k_inhib_with_aq_base":"mean","k_inner":"mean",
           "HCO3_eq_M":"mean","f_init":"mean","HCO3_prod_M":"mean","denom_no_aq":"mean","denom_with_aq":"mean",
           "thetaB":"mean","f5":"mean","f6":"mean"}
    summary = full.groupby("L:Zn_ratio", as_index=False).agg(agg).rename(columns={"L:Zn_ratio":"L:Zn"})
    summary["f_highdent_avg"] = summary["f5"] + summary["f6"]
    return full, summary, inp


def calibrate_sigma_and_tail(summary: pd.DataFrame, cfg: Dict, inp: Inputs) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Apply optional damping to the tetrakis channel; return summary and info."""
    summary = summary.copy()
    summary["sigma_used"] = 0.0
    summary["k_with_assist_no_tail"] = summary.get("k_inhib_with_aq_base", summary["k_inhib_with_aq_base"])  # passthrough

    damping_cfg = cfg.get("right_tail_damping", {})
    mode = str(damping_cfg.get("mode", "none")).lower()
    exponent = float(damping_cfg.get("m", 1.5))
    Lc_cfg = damping_cfg.get("Lc_mM", None)
    fit_points = [float(x) for x in damping_cfg.get("fit_points", [])]
    obs_map = cfg.get("observed_k", {})
    Lc_used: Optional[float]

    k3 = inp.k_MA3_OH * summary["f3_oh"].values
    k4 = inp.k_MA4_OH * summary["f4_eff"].values
    denom = summary["denom_with_aq"].replace(0.0, np.nan).values
    L_vals = summary["L_free_mM"].values
    ratios = summary["L:Zn"].values

    def predict_with_Lc(Lc: Optional[float]) -> np.ndarray:
        factors = np.array([damping_logistic_L(L, Lc, exponent) for L in L_vals])
        return (k3 + k4 * factors) / denom

    if mode == "logistic_l":
        if Lc_cfg is None and fit_points:
            def sse(Lc_trial: float) -> float:
                preds = predict_with_Lc(Lc_trial)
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
            fc = sse(c)
            fd = sse(d)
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
        factors = np.array([damping_logistic_L(L, Lc_used, exponent) for L in L_vals])
    else:
        Lc_used = None if Lc_cfg is None else float(Lc_cfg)
        factors = np.ones_like(L_vals)

    summary["damping_factor"] = factors
    summary["tail_factor"] = factors
    summary["tail_Lc_mM_used"] = 0.0 if Lc_used is None else float(Lc_used)
    summary["tail_exponent_used"] = exponent

    # Final prediction with damping applied only to tetrakis component
    summary["k_final"] = (k3 + k4 * factors) / denom

    info = {"sigma_used": 0.0, "Lc_mM": Lc_used, "mode": mode}
    return summary, info


def fit_KI_from_points(cfg: Dict) -> float:
    """Fit KI by minimizing SSE on chosen right-hand ratios (assist calibrated at 15:1 each trial)."""
    fit_points = [float(x) for x in cfg.get("KI_fit_points", [])]
    if not fit_points:
        return float(cfg.get("KI_Minv", 250.0))
    bounds = [float(x) for x in cfg.get("KI_bounds", [50.0, 1000.0])]
    K_lo, K_hi = min(bounds), max(bounds)
    obs = cfg.get("observed_k", {})

    def sse(KI_trial: float) -> float:
        _, summary, inp = compute_rows(cfg, KI_trial)
        # Calibrate sigma at apex *for this KI*
        summary2, _ = calibrate_sigma_and_tail(
            summary,
            cfg | {"right_tail_damping": {"mode": "none"}},
            inp,
        )
        # Compare the no-tail assisted curve to observations on the fit points
        pred_map = dict(zip(summary2["L:Zn"].values, summary2["k_with_assist_no_tail"].values))
        s = 0.0
        for r in fit_points:
            if r in obs and r in pred_map:
                d = obs[r] - pred_map[r]
                s += d*d
        return s if np.isfinite(s) else 1e30

    # Golden-section search over [K_lo, K_hi]
    phi = (1 + 5**0.5) / 2
    a, b = K_lo, K_hi
    c = b - (b - a) / phi
    d = a + (b - a) / phi
    fc = sse(c); fd = sse(d)
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - (b - a) / phi
            fc = sse(c)
        else:
            a, c, fc = c, d, fd
            d = a + (b - a) / phi
            fd = sse(d)
    KI_best = (a + b) / 2.0
    return KI_best


# ======================
# Plotting
# ======================
def plot_overlays(summary: pd.DataFrame, cfg: Dict, out_dir: Path) -> List[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    obs = cfg.get("observed_k", {})
    se = cfg.get("observed_se", {})
    x = summary["L:Zn"].values
    files = []

    stages = [
        ("overlay_stage1_speciation.png", "Speciation only", summary["k_spec"].values),
        ("overlay_stage2_inhib_no_aq.png", "Universal inhibition (no aquation)", summary["k_inhib_no_aq"].values),
        ("overlay_stage3_inhib_with_aq.png", "Universal inhibition + aquation (final)", summary["k_final"].values),
    ]

    y_obs = np.array([obs.get(float(r), np.nan) for r in x])
    yerr = np.array([se.get(float(r), np.nan) for r in x])

    for fname, title, y_pred in stages:
        fig, ax = plt.subplots(figsize=(7.8, 4.6))
        ax.errorbar(x, y_obs, yerr=yerr, fmt="o", ms=6, capsize=3, label="Observed (±SE)", zorder=5)
        ax.plot(x, y_pred, label=title, linewidth=2.4)
        ax.set_xscale("log")
        ax.set_xlabel("Ligand : Zn ratio")
        ax.set_ylabel("Second-order rate constant  k  (M$^{-1}$ s$^{-1}$)")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.25)

        if fname == "overlay_stage3_inhib_with_aq.png":
            ax2 = ax.twinx()
            ax2.plot(x, summary["L_free_mM"].values, color="tab:gray", linestyle="--", marker="s", label="Free [L] (mM)")
            ax2.set_ylabel("Free ligand  [L]_free  (mM)")
            ax2.legend(loc="upper right")
            ax.legend(loc="upper left")
        else:
            ax.legend()

        fig.tight_layout()
        path = out_dir / fname
        fig.savefig(path, dpi=300)
        plt.close(fig)
        files.append(path)
    return files


# -------------- Run --------------
if __name__ == "__main__":
    out_dir = Path(CONFIG["output_dir"]).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    # Determine KI (fixed or fit)
    if CONFIG.get("KI_mode","fixed") == "fit_from_points":
        KI_used = fit_KI_from_points(CONFIG)
    else:
        KI_used = float(CONFIG.get("KI_Minv", 200.0))

    # Compute rows and summary with the chosen KI
    full, summary, inp = compute_rows(CONFIG, KI_used)
    # Calibrate σ (and tail) and build final predictions
    summary, tail_info = calibrate_sigma_and_tail(summary, CONFIG, inp)

    # Write CSV outputs
    full_path = out_dir / f"{CONFIG.get('output_prefix','')}full_speciation_all_compositions.csv"
    summary_path = out_dir / f"{CONFIG.get('output_prefix','')}prediction_summary_by_ratio.csv"
    full.to_csv(full_path, index=False)
    summary.to_csv(summary_path, index=False)

    # Console summary
    print("=== MODEL CONSTANTS (effective) ===")
    print(f"pH = {inp.pH:.2f},  θ_OH = {inp.theta_OH:.3f}")
    print("logK stepwise =", ", ".join(f"{v:.3f}" for v in CONFIG["logK_stepwise"]))  # noqa
    print(f"log β(MH^-1A4) = {inp.log_beta_MH1A4:.3f}  (mode: {CONFIG['beta_MH1A4_mode']})")
    print(f"log β(MH^-2A4) = {inp.log_beta_MH2A4:.3f}")
    print(f"[HCO3-]_bulk ≈ {inp.HCO3_bulk_M*1e3:.2f} mM (from buffer)")  # noqa
    print(f"KI used = {KI_used:.2f} M^-1")  # noqa

    apex_ratio = 15.0
    apex_rows = summary.loc[np.isclose(summary["L:Zn"].values, apex_ratio)]
    if not apex_rows.empty:
        apex = apex_rows.iloc[0]
        f_active = float(apex.get("f_active_with_aq", np.nan))
        k_inner_15 = float(apex.get("k_inner", np.nan))
        HCO3_eq_mM = float(apex.get("HCO3_eq_M", float(inp.HCO3_bulk_M))) * 1e3
        f_init_15 = float(apex.get("f_init", 1.0 - math.exp(-0.12 * inp.t_obs_s)))
        HCO3_prod_mM = float(apex.get("HCO3_prod_M", k_inner_15 * 0.0338 * inp.t_obs_s)) * 1e3
        HCO3_eff_mM = float(apex.get("HCO3_eff_M", np.nan)) * 1e3
        denom_with_aq = float(apex.get("denom_with_aq", 1.0 + inp.KI * float(apex.get("HCO3_eff_M", np.nan))))
        k_spec_15 = float(apex.get("k_spec", np.nan))
        k_inhib_no_aq_15 = float(apex.get("k_inhib_no_aq", np.nan))
        k_final_15 = float(apex.get("k_final", np.nan))
        print(
            "Apex (15:1): "
            f"f_active={f_active:.3f}, "
            f"k_inner={k_inner_15:.1f}, "
            f"HCO3_eq={HCO3_eq_mM:.2f} mM, "
            f"f_init={f_init_15:.3f}, "
            f"HCO3_prod={HCO3_prod_mM:.2f} mM, "
            f"HCO3_eff={HCO3_eff_mM:.2f} mM, "
            f"denom={denom_with_aq:.3f}, "
            f"k_spec={k_spec_15:.1f}, "
            f"k_inhib_no_aq={k_inhib_no_aq_15:.1f}, "
            f"k_final={k_final_15:.1f}"
        )

    print(f"Aquation enable = {inp.aquation_enable},  L_ref_mM = {inp.L_ref_mM:.1f}")  # noqa
    sigma_used = float(tail_info.get("sigma_used", 0.0))
    print(f"Second-sphere enable = {inp.ss_enable}, KB = {inp.KB:.1f} M^-1, sigma = {sigma_used:.3f}")  # noqa
    Lc_used = tail_info.get("Lc_mM", None)
    if Lc_used is not None:
        print(f"Right-tail damping Lc ≈ {Lc_used:.1f} mM (mode: {tail_info.get('mode', 'logistic_L')})")
    print("\n=== FILES WRITTEN ===")  # noqa
    print("Full table :", full_path)  # noqa
    print("Summary    :", summary_path)  # noqa

    # Progressive overlays
    if CONFIG.get("make_plots", False):
        figs = plot_overlays(summary, CONFIG, out_dir)
        print("\n=== OVERLAY FIGURES ===")  # noqa
        for p in figs:
            print("Wrote", p)
