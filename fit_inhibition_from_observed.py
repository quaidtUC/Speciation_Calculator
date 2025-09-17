from __future__ import annotations
"""
Fit a bicarbonate product-inhibition term against observed rate constants at pH 9.

Inputs:
- Literature/observed.xlsx: columns ["mim : zinc", "weighted k", "SE k"]

Model:
- Uses zn_imidazole_speciation_model to predict k vs L:Zn ratio (averaged over Zn totals).
- Supports two inhibition modes:
  1) feedback:   Phi = 1/(1 + gamma * k_raw)   [default]
  2) bulk_product: Phi = 1/(1 + kappa * [HCO3-]) with provided HCO3 (constant)

Fitting strategy:
- feedback mode: jointly estimate gamma and optimal global scale S
  For any gamma, predicted k = S * (k_raw * Phi(gamma; k_raw)).
  The optimal S has a closed form in weighted least squares.
  We then 1D-search gamma >= 0 to minimize weighted SSE.

Outputs:
- Writes a CSV overlay of observed vs predictions in outputs/fit_feedback.csv
- Prints best-fit parameters and simple fit diagnostics.
"""
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import xml.etree.ElementTree as ET
import zipfile

import zn_imidazole_speciation_model as model


# -----------------------------
# Observed data reader (xlsx)
# -----------------------------
@dataclass
class ObservedData:
    ratios: List[float]
    k: List[float]
    se: List[float]


def read_observed_xlsx(path: Path) -> ObservedData:
    """Minimal XLSX reader for the specific simple sheet format used here."""
    with zipfile.ZipFile(path, 'r') as zf:
        sheet = ET.fromstring(zf.read('xl/worksheets/sheet1.xml'))
    # Namespace nuances are irrelevant since we access tags by suffix
    rows = sheet.find('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}sheetData')
    data: List[Tuple[float, float, float]] = []
    for ri, row in enumerate(rows.findall('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}row')):
        if ri == 0:
            continue  # skip header
        cells = row.findall('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}c')
        vals: List[float] = []
        for c in cells:
            v = c.find('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}v')
            if v is None or v.text is None:
                vals.append(float('nan'))
            else:
                vals.append(float(v.text))
        if len(vals) >= 3:
            data.append((vals[0], vals[1], vals[2]))
    ratios = [a for a,_,_ in data]
    k = [b for _,b,_ in data]
    se = [c for _,_,c in data]
    return ObservedData(ratios, k, se)


# -----------------------------
# Fitting helpers
# -----------------------------
def _run_summary(cfg: Dict) -> Dict[float, float]:
    """Return mapping ratio -> predicted average k for the given cfg."""
    _, summary = model.run_model(cfg)
    mapping = {}
    for _, row in summary.iterrows():
        mapping[float(row['L:Zn'])] = float(row['k_pred_avg'])
    return mapping


def fit_feedback_gamma_and_scale(cfg_base: Dict, ratios: List[float], k_obs: List[float], se_obs: List[float]) -> Tuple[float, float, float]:
    """
    Fit gamma (feedback) and S (scale) by weighted least squares.
    Returns (gamma_best, S_best, sse_best).
    """
    # Ensure the model computes inhibition using feedback on k_raw
    cfg0 = dict(cfg_base)
    cfg0['inhibition_mode'] = 'feedback'
    cfg0['kappa_HCO3_Minv'] = 0.0
    cfg0['HCO3_M'] = 0.0
    cfg0['gamma_feedback'] = 0.0
    cfg0['second_sphere_scale_S'] = 1.0
    cfg0['ratios_L_to_Zn'] = ratios

    # Precompute k_raw_unit per ratio by trick: set gamma=0, S=1 then read back components
    # We can't access internal k_raw vector directly, so we will reuse model output twice per gamma.

    def evaluate_for_gamma(gamma: float) -> Tuple[List[float], float]:
        cfg = dict(cfg0)
        cfg['gamma_feedback'] = float(max(0.0, gamma))
        k_map = _run_summary(cfg)
        k_unit = [k_map[r] for r in ratios]
        # Solve optimal S in closed form: minimize sum(w*(S*u - y)^2)
        w = [1.0/(max(1e-12, s)**2) for s in se_obs]
        num = sum(wi * ui * yi for wi, ui, yi in zip(w, k_unit, k_obs))
        den = sum(wi * ui * ui for wi, ui in zip(w, k_unit))
        S_opt = num/den if den > 0 else 1.0
        return k_unit, S_opt

    def sse_for_gamma(gamma: float) -> Tuple[float, float]:
        k_unit, S_opt = evaluate_for_gamma(gamma)
        sse = 0.0
        for yi, ui, si in zip(k_obs, k_unit, se_obs):
            pred = S_opt * ui
            sse += ((pred - yi) / max(1e-12, si))**2
        return sse, S_opt

    # Golden-section search on gamma in [0, g_hi]
    # First, bracket a minimum by expanding g_hi
    g_lo, g_hi = 0.0, 1e-3
    sse_lo, S_lo = sse_for_gamma(g_lo)
    sse_hi, S_hi = sse_for_gamma(g_hi)
    it = 0
    while sse_hi < sse_lo and it < 20:
        g_lo, sse_lo = g_hi, sse_hi
        g_hi *= 3.0
        sse_hi, S_hi = sse_for_gamma(g_hi)
        it += 1

    phi = (1.0 + math.sqrt(5.0)) / 2.0
    invphi = 1.0/phi
    a, b = 0.0, g_hi
    c = b - invphi*(b - a)
    d = a + invphi*(b - a)
    sse_c, S_c = sse_for_gamma(c)
    sse_d, S_d = sse_for_gamma(d)
    for _ in range(60):
        if sse_c < sse_d:
            b, sse_d = d, sse_c
            d = c
            sse_d = sse_c
            c = b - invphi*(b - a)
            sse_c, S_c = sse_for_gamma(c)
        else:
            a, sse_c = c, sse_d
            c = d
            sse_c = sse_d
            d = a + invphi*(b - a)
            sse_d, S_d = sse_for_gamma(d)

    # Best at midpoint
    g_best = 0.5*(a + b)
    sse_best, S_best = sse_for_gamma(g_best)
    return g_best, S_best, sse_best


def main():
    obs_path = Path('Literature/observed.xlsx')
    obs = read_observed_xlsx(obs_path)

    cfg = dict(model.CONFIG)
    cfg['pH'] = 9.0
    cfg['ratios_L_to_Zn'] = obs.ratios
    # Default Zn totals in model are used and averaged

    # Fit feedback gamma and S
    gamma, S, sse = fit_feedback_gamma_and_scale(cfg, obs.ratios, obs.k, obs.se)

    # Build final predictions with best-fit parameters
    cfg_fit = dict(cfg)
    cfg_fit['inhibition_mode'] = 'feedback'
    cfg_fit['gamma_feedback'] = float(gamma)
    cfg_fit['second_sphere_scale_S'] = float(S)
    cfg_fit['kappa_HCO3_Minv'] = 0.0
    cfg_fit['HCO3_M'] = 0.0

    _, summary = model.run_model(cfg_fit)
    pred_map = {float(r['L:Zn']): float(r['k_pred_avg']) for _, r in summary.iterrows()}

    # Write overlay CSV
    out_dir = Path(model.CONFIG.get('output_dir', 'outputs'))
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / 'fit_feedback.csv'
    with open(out_csv, 'w') as f:
        f.write('ratio,k_obs,se_obs,k_pred\n')
        for r, y, s in zip(obs.ratios, obs.k, obs.se):
            f.write(f"{r},{y},{s},{pred_map[r]}\n")

    print('=== Feedback inhibition fit (Phi = 1/(1 + gamma * k_raw)) ===')
    print(f"Best gamma       : {gamma:.6g} (s / M)")
    print(f"Best scale S     : {S:.6g}")
    print(f"Weighted SSE     : {sse:.3f}")
    print(f"Overlay written  : {out_csv}")


if __name__ == '__main__':
    main()

