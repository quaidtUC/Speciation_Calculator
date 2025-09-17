from __future__ import annotations
"""
Create an overlay plot of:
- Experimental observed rates with error bars from Literature/observed.xlsx
- Original model predictions (pre-inhibition) from outputs/prediction_summary_by_ratio.csv
- New fitted predictions from outputs/fit_feedback.csv

Output: outputs/overlay_feedback_vs_original.png

Notes:
- Requires matplotlib. Install with: pip install matplotlib
- Assumes you've already run zn_imidazole_speciation_model.py to produce the original
  prediction_summary_by_ratio.csv and run fit_inhibition_from_observed.py to produce fit_feedback.csv.
"""
import csv
from pathlib import Path
from typing import Dict, List, Tuple

import zipfile
import xml.etree.ElementTree as ET

import matplotlib.pyplot as plt


def read_observed_xlsx(path: Path) -> Tuple[List[float], List[float], List[float]]:
    with zipfile.ZipFile(path, 'r') as zf:
        sheet = ET.fromstring(zf.read('xl/worksheets/sheet1.xml'))
    rows = sheet.find('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}sheetData')
    ratios: List[float] = []
    k_obs: List[float] = []
    se_obs: List[float] = []
    for ri, row in enumerate(rows.findall('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}row')):
        if ri == 0:
            continue
        cells = row.findall('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}c')
        vals: List[float] = []
        for c in cells:
            v = c.find('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}v')
            vals.append(float(v.text) if v is not None and v.text is not None else float('nan'))
        if len(vals) >= 3:
            ratios.append(vals[0])
            k_obs.append(vals[1])
            se_obs.append(vals[2])
    return ratios, k_obs, se_obs


def read_original_summary(path: Path) -> Dict[float, float]:
    mapping: Dict[float, float] = {}
    with open(path, 'r', newline='') as f:
        r = csv.DictReader(f)
        for row in r:
            # columns: L:Zn, L_free_avg_mM, f_MA3_avg, f_MA4OH_avg, f_active_avg, k_pred_avg
            try:
                ratio = float(row['L:Zn'])
                k = float(row['k_pred_avg'])
                mapping[ratio] = k
            except Exception:
                continue
    return mapping


def read_fit_overlay(path: Path) -> Dict[float, float]:
    mapping: Dict[float, float] = {}
    with open(path, 'r', newline='') as f:
        r = csv.DictReader(f)
        for row in r:
            try:
                ratio = float(row['ratio'])
                k = float(row['k_pred'])
                mapping[ratio] = k
            except Exception:
                continue
    return mapping


def main():
    obs_xlsx = Path('Literature/observed.xlsx')
    orig_csv = Path('outputs/prediction_summary_by_ratio.csv')
    fit_csv = Path('outputs/fit_feedback.csv')

    ratios_obs, k_obs, se_obs = read_observed_xlsx(obs_xlsx)
    orig_map = read_original_summary(orig_csv)
    fit_map = read_fit_overlay(fit_csv)

    ratios = sorted(set(ratios_obs) & set(orig_map.keys()) & set(fit_map.keys()))
    x = ratios
    y_orig = [orig_map[r] for r in x]
    y_fit = [fit_map[r] for r in x]
    y_obs = [k_obs[ratios_obs.index(r)] for r in x]
    e_obs = [se_obs[ratios_obs.index(r)] for r in x]

    plt.figure(figsize=(8, 5))
    # Observed with error bars
    plt.errorbar(x, y_obs, yerr=e_obs, fmt='o', color='black', ecolor='gray', capsize=3, label='Observed (pH 9)')
    # Original model (no inhibition)
    plt.plot(x, y_orig, linestyle='--', color='#d62728', marker='s', label='Original model')
    # New fitted model (feedback inhibition)
    plt.plot(x, y_fit, linestyle='-', color='#1f77b4', marker='o', label='Fitted (feedback)')

    plt.xlabel('L:Zn ratio (molar)')
    plt.ylabel('Rate constant (s$^{-1}$)')
    plt.title('Observed vs Original and Fitted Predictions (pH 9)')
    plt.legend()
    plt.tight_layout()

    out = Path('outputs/overlay_feedback_vs_original.png')
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out, dpi=200)
    print(f'Wrote {out}')


if __name__ == '__main__':
    main()

