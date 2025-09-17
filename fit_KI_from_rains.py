from __future__ import annotations
"""
Estimate bicarbonate KI from Rains et al. data you paste into a CSV.

Input CSV format (see Literature/rains_inhibition_template.csv):
  series,HCO3_mM,rate,se
  seriesA,0,1.00,0.05
  seriesA,10,0.82,0.05
  ...

Model per series:
  rate([B]) = v0 / (1 + [B]/KI), with [B] = [HCO3-].
  Fits v0 and KI >= 0 via weighted least squares.

Outputs:
  - Prints fitted KI (mM) and v0 per series.
  - Writes outputs/rains_KI_fits.csv
"""
import csv
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple


@dataclass
class SeriesData:
    B_mM: List[float]
    rate: List[float]
    se: List[float]


def read_series(path: Path) -> Dict[str, SeriesData]:
    table: Dict[str, SeriesData] = {}
    by_key: Dict[str, List[Tuple[float,float,float]]] = defaultdict(list)
    with open(path, 'r', newline='') as f:
        r = csv.DictReader((row for row in f if not row.strip().startswith('#')))
        for row in r:
            key = row['series']
            B = float(row['HCO3_mM'])
            y = float(row[row.get('rate') and 'rate' or (row.get('rate_rel') and 'rate_rel' or 'weighted k')]) if 'rate' in row or 'rate_rel' in row or 'weighted k' in row else float(row['y'])
            se = float(row.get('se') or row.get('se_rel') or row.get('SE k') or 0.0)
            by_key[key].append((B, y, se))
    for k, rows in by_key.items():
        rows.sort(key=lambda t: t[0])
        B_mM = [t[0] for t in rows]
        y = [t[1] for t in rows]
        se = [t[2] if t[2] > 0 else 1.0 for t in rows]
        table[k] = SeriesData(B_mM, y, se)
    return table


def fit_v0_KI(B_mM: List[float], y: List[float], se: List[float]) -> Tuple[float, float, float]:
    """Fit v0 and KI (mM). Returns (v0, KI_mM, sse)."""
    # Simple 1D search on KI with closed-form v0 for each KI
    def sse_for_KI(KI_mM: float) -> Tuple[float, float]:
        # v = v0 / (1 + B/KI) => v0 multiplies basis u_i = 1/(1 + B_i/KI)
        if KI_mM <= 0:
            KI_mM = 1e-9
        u = [1.0/(1.0 + (Bi / KI_mM)) for Bi in B_mM]
        w = [1.0/(max(1e-12, si)**2) for si in se]
        num = sum(wi * ui * yi for wi, ui, yi in zip(w, u, y))
        den = sum(wi * ui * ui for wi, ui in zip(w, u))
        v0 = num/den if den > 0 else 0.0
        sse = sum(((v0*ui - yi)/max(1e-12, si))**2 for ui, yi, si in zip(u, y, se))
        return sse, v0

    # Bracket a minimum in KI
    KI_lo, KI_hi = 0.1, 1.0
    sse_lo, _ = sse_for_KI(KI_lo)
    sse_hi, _ = sse_for_KI(KI_hi)
    it = 0
    while sse_hi < sse_lo and it < 40:
        KI_lo, sse_lo = KI_hi, sse_hi
        KI_hi *= 2.0
        sse_hi, _ = sse_for_KI(KI_hi)
        it += 1

    # Golden-section search in [0, KI_hi]
    a, b = 1e-6, KI_hi
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    invphi = 1.0/phi
    c = b - invphi*(b - a)
    d = a + invphi*(b - a)
    sse_c, _ = sse_for_KI(c)
    sse_d, _ = sse_for_KI(d)
    for _ in range(80):
        if sse_c < sse_d:
            b, sse_d = d, sse_c
            d = c
            sse_d = sse_c
            c = b - invphi*(b - a)
            sse_c, _ = sse_for_KI(c)
        else:
            a, sse_c = c, sse_d
            c = d
            sse_c = sse_d
            d = a + invphi*(b - a)
            sse_d, _ = sse_for_KI(d)

    KI_best = 0.5*(a + b)
    sse_best, v0_best = sse_for_KI(KI_best)
    return v0_best, KI_best, sse_best


def main():
    in_path = Path('Literature/rains_inhibition_template.csv')  # replace with your filled-in CSV
    series = read_series(in_path)
    out_dir = Path('outputs')
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / 'rains_KI_fits.csv'
    with open(out_path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['series','v0','KI_mM','Weighted_SSE'])
        for key, data in series.items():
            v0, KI_mM, sse = fit_v0_KI(data.B_mM, data.rate, data.se)
            w.writerow([key, f"{v0:.6g}", f"{KI_mM:.6g}", f"{sse:.3f}"])
            print(f"{key}: v0={v0:.6g}, KI={KI_mM:.6g} mM, SSE={sse:.3f}")
    print(f"Wrote {out_path}")


if __name__ == '__main__':
    main()

