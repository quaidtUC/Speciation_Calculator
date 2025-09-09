"""
Adjust equilibrium constants for ionic strength using the Davies equation (25 °C).

Notes and assumptions:
- Uses Davies: log10(gamma_i) = -A z_i^2 * ( sqrt(I)/(1+sqrt(I)) - 0.3 I ), A≈0.509 at 25 °C.
- Treats neutral species (e.g., N-methylimidazole L) as gamma=1.
- Charges assumed for this system:
  Zn2+ = +2; L = 0; MA_n = +2 (n=1..6); MH^-1A4 = +1; MH^-2A4 = 0; H+ = +1.
- Stepwise K_n corrections cancel under Davies because reactant and product carry +2 charge,
  but we compute them generically for completeness.
- Hydrolyzed tetrakis cumulative β include H+, so they shift with I.

This is an approximation. For high-accuracy across wider I ranges, SIT or Pitzer models
with specific interaction parameters are recommended if available.
"""
from __future__ import annotations
from typing import Dict, List, Tuple
import math


def davies_log_gamma(z: int, I: float, A: float = 0.509) -> float:
    """Return log10(gamma_i) via Davies equation at ionic strength I (M) and charge z."""
    if I <= 0:
        return 0.0
    sqrtI = math.sqrt(I)
    return -A * (z*z) * (sqrtI / (1.0 + sqrtI) - 0.3 * I)


def adjust_logK_stepwise(logK_stepwise: List[float], I_ref: float, I_new: float) -> List[float]:
    """
    Adjust stepwise logK_n for M A_(n-1) + L -> M A_n.
    Assumed charges: z(MA_n)=+2, z(MA_{n-1})=+2, z(L)=0 => Δ≈0 under Davies.
    Returns adjusted list (same length) for completeness.
    """
    z_prod = 2
    z_react = 2
    lg_prod_ref = davies_log_gamma(z_prod, I_ref)
    lg_react_ref = davies_log_gamma(z_react, I_ref)
    lg_prod_new = davies_log_gamma(z_prod, I_new)
    lg_react_new = davies_log_gamma(z_react, I_new)

    delta = (lg_prod_new - lg_react_new) - (lg_prod_ref - lg_react_ref)
    if abs(delta) < 1e-12:
        return list(logK_stepwise)
    return [lk + delta for lk in logK_stepwise]


def adjust_logbeta_hydrolysis(
    log_beta_MH1A4: float,
    log_beta_MH2A4: float,
    I_ref: float,
    I_new: float,
) -> Tuple[float, float]:
    """
    Adjust cumulative hydrolysis constants:
      β(MH^-1A4): M + 4A + H^-1 -> MH^-1A4
      β(MH^-2A4): M + 4A + H^-2 -> MH^-2A4
    Using charges: z(M)=+2, z(MH^-1A4)=+1, z(MH^-2A4)=0, z(H+)=+1, z(A)=0

    Δ logβ = [logγ(product) - logγ(M)] + q*logγ(H+), with q = 1 or 2.
    We compute difference between I_new and I_ref and add to the reference logβ.
    """
    lg_M_ref = davies_log_gamma(+2, I_ref)
    lg_M_new = davies_log_gamma(+2, I_new)
    lg_H_ref = davies_log_gamma(+1, I_ref)
    lg_H_new = davies_log_gamma(+1, I_new)

    # MH^-1A4 (z=+1)
    lg_prod1_ref = davies_log_gamma(+1, I_ref)
    lg_prod1_new = davies_log_gamma(+1, I_new)
    delta1 = ((lg_prod1_new - lg_M_new) + (lg_H_new)) - ((lg_prod1_ref - lg_M_ref) + (lg_H_ref))

    # MH^-2A4 (z=0)
    lg_prod2_ref = davies_log_gamma(0, I_ref)
    lg_prod2_new = davies_log_gamma(0, I_new)
    delta2 = ((lg_prod2_new - lg_M_new) + 2.0 * (lg_H_new)) - ((lg_prod2_ref - lg_M_ref) + 2.0 * (lg_H_ref))

    return log_beta_MH1A4 + delta1, log_beta_MH2A4 + delta2


def adjust_constants(
    logK_stepwise: List[float],
    log_beta_MH1A4: float,
    log_beta_MH2A4: float,
    I_ref: float,
    I_new: float,
) -> Tuple[List[float], float, float]:
    """Convenience wrapper for adjusting all constants from I_ref to I_new."""
    adj_logK = adjust_logK_stepwise(logK_stepwise, I_ref, I_new)
    adj_b1, adj_b2 = adjust_logbeta_hydrolysis(log_beta_MH1A4, log_beta_MH2A4, I_ref, I_new)
    return adj_logK, adj_b1, adj_b2

