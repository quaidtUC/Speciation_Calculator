from __future__ import annotations
import math
from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd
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
    # Here, w8/w5 = (β(MH^-1A4)/β(MA4)) * [H+]^-1 (independent of [L]).
    "parity": {
        "pH": 9.00,                 # calibration pH
        "target_ratio_w8_over_w5": 1.0  # =1.0 => MA4–OH parity with MA4 at pH 9
    },

    # ---- System conditions ----
    "pH": 9.00,
    "ratios_L_to_Zn": [3,4,10,15,25,37.5,50,100,175,250],  # compositions to evaluate
    "Zn_totals_mM": [1.00, 0.50, 0.25],                    # mM; the script averages over these per ratio

    # ---- Kinetics (inner-sphere only) ----
    "k_MA3_OH": 511.0,    # M^-1 s^-1  (from WFT)
    "k_MA4_OH": 1494.0,   # M^-1 s^-1  (from WFT)

    # Optional global second-sphere scale (S) and product-inhibition
    # Two modes are supported (see predicted_k):
    #   - bulk_product: Φ = 1/(1 + kappa_HCO3 * HCO3_M)
    #   - feedback:     Φ = 1/(1 + gamma_feedback * k_raw)
    # Default is no inhibition when both kappa_HCO3 and gamma_feedback are 0.
    "second_sphere_scale_S": 1.0,         # 1.0 = no scaling
    "kappa_HCO3_Minv": 0.0,               # inhibition strength (M^-1); used in bulk_product mode
    "HCO3_M": 0.0,                        # estimated [HCO3-] (M) for bulk_product mode
    "inhibition_mode": "bulk_product",    # "none" | "bulk_product" | "feedback"
    "gamma_feedback": 0.0,                # feedback mode parameter (s / M)

    # ---- Output ----
    "output_dir": "outputs",              # write CSVs here (folder auto-created)
    "output_prefix": "",                  # optional prefix for file names

    # ---- Numerical options ----
    "bisection_tol_abs": 1e-15,           # absolute tolerance (M) for solving [L]
    "bisection_max_iter": 300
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
    S: float
    kappa_HCO3: float
    HCO3_M: float
    inhibition_mode: str
    gamma_feedback: float
    tol: float
    max_iter: int


def build_inputs(cfg: Dict) -> Inputs:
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

    S = float(cfg["second_sphere_scale_S"])
    kappa = float(cfg["kappa_HCO3_Minv"])
    HCO3_M = float(cfg["HCO3_M"])
    inhibition_mode = str(cfg.get("inhibition_mode", "bulk_product")).lower()
    gamma_feedback = float(cfg.get("gamma_feedback", 0.0))

    tol = float(cfg["bisection_tol_abs"])
    max_iter = int(cfg["bisection_max_iter"])

    return Inputs(pH, H, cfg["logK_stepwise"], beta_bind,
                  log_beta_MH1A4, log_beta_MH2A4, beta_MH1A4, beta_MH2A4,
                  pKa_LH, pKa_M_OH2, theta_OH,
                  k_MA3_OH, k_MA4_OH, S, kappa, HCO3_M, inhibition_mode, gamma_feedback, tol, max_iter)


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
    f, Q = species_fractions(L, inp)
    # Concentrations of Zn species in M: [species_i] = M_tot * f_i
    conc = M_tot * f[1:]  # exclude free M (index 0)
    nu = np.array([1,2,3,4,5,6,4,4], dtype=float)  # ligands per species
    bound_L = float(np.dot(nu, conc))
    return L_tot - (L + ratio_LH*L + bound_L)


def solve_free_ligand(M_tot: float, L_tot: float, inp: Inputs) -> float:
    """
    Solve ligand mass balance by bisection on [0, L_tot].
    Expands upper bound if necessary to bracket the root.
    """
    a, b = 0.0, max(L_tot, 1e-16)
    fa = ligand_residual(a, M_tot, L_tot, inp)
    fb = ligand_residual(b, M_tot, L_tot, inp)

    it = 0
    while fb > 0 and it < 200:
        b = 1.5*(b + L_tot)  # expand to ensure sign change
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


# =====================
# Kinetic mixing model
# =====================
def predicted_k(f: np.ndarray, inp: Inputs) -> float:
    """
    Inner-sphere rate mix:
      MA3–OH fraction = f[3] * θ_OH
      MA4–OH fraction = f[7]
      k_pred = S * ( k3 * f(MA3–OH) + k4 * f(MA4–OH) ) * Φ
      Φ = 1/(1 + κ [HCO3-])   -- optional product inhibition (disabled if κ=0 or [HCO3-]=0)
    """
    f_MA3_OH = f[3] * inp.theta_OH
    f_MA4_OH = f[7]
    # Compute k_raw using unit second-sphere scale so that any feedback inhibition
    # depends only on intrinsic inner-sphere activity, not the global scale S.
    k_raw = inp.k_MA3_OH * f_MA3_OH + inp.k_MA4_OH * f_MA4_OH

    mode = inp.inhibition_mode
    if mode == "none":
        Phi = 1.0
    elif mode == "bulk_product":
        Phi = 1.0 / (1.0 + inp.kappa_HCO3 * inp.HCO3_M) if (inp.kappa_HCO3 > 0 and inp.HCO3_M > 0) else 1.0
    elif mode == "feedback":
        Phi = 1.0 / (1.0 + max(0.0, inp.gamma_feedback) * max(0.0, k_raw))
    else:
        raise ValueError("inhibition_mode must be 'none', 'bulk_product', or 'feedback'.")

    return inp.S * k_raw * Phi


# ======================
# Main computation loop
# ======================
def run_model(cfg: Dict) -> Tuple[pd.DataFrame, pd.DataFrame]:
    inp = build_inputs(cfg)

    ratios = [float(x) for x in cfg["ratios_L_to_Zn"]]
    Zn_totals_mM = [float(x) for x in cfg["Zn_totals_mM"]]

    rows = []
    for Zn_mM in Zn_totals_mM:
        M_tot = Zn_mM * 1e-3  # -> M
        for r in ratios:
            L_tot = r * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            f, Q = species_fractions(L_free, inp)

            # HH variables
            ratio_LH_to_L = 10.0**(inp.pKa_LH - inp.pH)
            LH_plus = L_free * ratio_LH_to_L

            # Species concentrations (mM)
            conc_mM = (M_tot * f) * 1e3

            # Mass fractions among Zn-containing species (using simple molar masses)
            MW_Zn, MW_L, MW_OH = 65.38, 82.10, 17.01
            MW = {
                "M": MW_Zn,
                "MA1": MW_Zn + MW_L,
                "MA2": MW_Zn + 2*MW_L,
                "MA3": MW_Zn + 3*MW_L,
                "MA4": MW_Zn + 4*MW_L,
                "MA5": MW_Zn + 5*MW_L,
                "MA6": MW_Zn + 6*MW_L,
                "MH-1A4": MW_Zn + 4*MW_L + MW_OH,
                "MH-2A4": MW_Zn + 4*MW_L + 2*MW_OH,
            }
            labels = ["M","MA1","MA2","MA3","MA4","MA5","MA6","MH-1A4","MH-2A4"]
            conc_M = M_tot * f
            mass_contrib = {lab: conc_M[i]*MW[lab] for i,lab in enumerate(labels)}
            mass_total = sum(mass_contrib.values())
            mass_frac = {lab: mass_contrib[lab]/mass_total for lab in labels}

            # Kinetics
            k_pred = predicted_k(f, inp)
            f_active = f[3]*inp.theta_OH + f[7]

            base = {
                "pH": inp.pH,
                "Zn_total_mM": Zn_mM,
                "L:Zn_ratio": r,
                "L_total_mM": L_tot*1e3,
                "L_free_mM": L_free*1e3,
                "ratio_LH_to_L": ratio_LH_to_L,
                "LH+_free_mM": LH_plus*1e3,
                "theta_OH": inp.theta_OH,
                "Q": Q,
                "f_MA3": f[3],
                "f_MA4OH": f[7],
                "f_active_total": f_active,
                "k3_part": inp.k_MA3_OH * (f[3]*inp.theta_OH),
                "k4_part": inp.k_MA4_OH * f[7],
                "k_pred_M-1s-1": k_pred,
            }

            # Attach species concentrations, mole fractions, mass fractions
            for i, lab in enumerate(labels):
                base[f"conc_mM_{lab}"] = conc_mM[i]
                base[f"mole_frac_{lab}"] = f[i]
                base[f"mass_frac_{lab}"] = mass_frac[lab]

            rows.append(base)

    full = pd.DataFrame(rows)

    # Summary by ratio: average across Zn totals for comparability to "weighted k"
    summary = full.groupby("L:Zn_ratio", as_index=False).agg({
        "L_free_mM": "mean",
        "f_MA3": "mean",
        "f_MA4OH": "mean",
        "f_active_total": "mean",
        "k_pred_M-1s-1": "mean"
    }).rename(columns={
        "L:Zn_ratio": "L:Zn",
        "L_free_mM": "L_free_avg_mM",
        "f_MA3": "f_MA3_avg",
        "f_MA4OH": "f_MA4OH_avg",
        "f_active_total": "f_active_avg",
        "k_pred_M-1s-1": "k_pred_avg"
    })

    return full, summary


def write_outputs(full: pd.DataFrame, summary: pd.DataFrame, cfg: Dict) -> Tuple[Path, Path]:
    out_dir = Path(cfg["output_dir"]).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = cfg.get("output_prefix", "")
    full_path = out_dir / f"{prefix}full_speciation_all_compositions.csv"
    summary_path = out_dir / f"{prefix}prediction_summary_by_ratio.csv"
    full.to_csv(full_path, index=False)
    summary.to_csv(summary_path, index=False)
    return full_path, summary_path


def print_effective_constants(cfg: Dict) -> None:
    inp = build_inputs(cfg)
    print("=== MODEL CONSTANTS (effective) ===")
    print(f"pH = {inp.pH:.2f},  θ_OH = {inp.theta_OH:.3f}")
    print("logK stepwise =", ", ".join(f"{v:.3f}" for v in cfg["logK_stepwise"]))
    print(f"log β(MH^-1A4) = {inp.log_beta_MH1A4:.3f}  (mode: {cfg['beta_MH1A4_mode']})")
    print(f"log β(MH^-2A4) = {inp.log_beta_MH2A4:.3f}")


# -------------- Run --------------
if __name__ == "__main__":
    print_effective_constants(CONFIG)
    full, summary = run_model(CONFIG)
    full_path, summary_path = write_outputs(full, summary, CONFIG)

    print("\n=== FILES WRITTEN ===")
    print("Full table :", full_path)
    print("Summary    :", summary_path)

    # Print a small sanity slice for quick inspection
    def _slice(df, ratio):
        return df[(df["L:Zn_ratio"]==ratio)][["Zn_total_mM","L_free_mM","f_MA3","f_MA4OH","f_active_total","k_pred_M-1s-1"]].round(3)

    for ratio in (4.0, 15.0):
        sl = _slice(full, ratio)
        print(f"\n=== Sanity check (subset: {ratio}:1) ===")
        print(sl.to_string(index=False))
