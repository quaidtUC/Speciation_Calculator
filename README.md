# Speciation Calculator (Zn–methylimidazole)

This project provides a Python script to compute pH‑dependent speciation of Zn with N‑methylimidazole, including hydrolyzed tetrakis species, and predicts inner‑sphere kinetics from active species.

## Quickstart

- Python 3.9+
- Install deps:
  - `python -m venv .venv && source .venv/bin/activate` (PowerShell: `.venv\\Scripts\\Activate`)
  - `python -m pip install -r requirements.txt`
- Run:
  - `python zn_imidazole_speciation_model.py`
- Outputs (default in `outputs/`):
  - `outputs/full_speciation_all_compositions.csv`
  - `outputs/prediction_summary_by_ratio.csv`

## Configuration

Edit `CONFIG` at the top of `zn_imidazole_speciation_model.py`:
- `pH`, `ratios_L_to_Zn`, `Zn_totals_mM`
- Hydrolysis parity mode via `beta_MH1A4_mode` (`calibrate_parity` or `fixed`)
- Kinetic constants `k_MA3_OH`, `k_MA4_OH`
- Output location via `output_dir` and optional `output_prefix`

Refer to `zn_imidazole_speciation_model.md` for the script explanation and inline comments.
