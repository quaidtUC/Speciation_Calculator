# Speciation Calculator (Zn–methylimidazole)

This project provides a Python script to compute pH‑dependent speciation of Zn with N‑methylimidazole, including hydrolyzed tetrakis species, and predicts inner‑sphere kinetics from active species.

## Quickstart

- Python 3.9+
- Install deps:
  - `python -m venv .venv && source .venv/bin/activate` (PowerShell: `.venv\\Scripts\\Activate`)
  - `python -m pip install -r requirements.txt`
- Run:
  - `python zn_imidazole_speciation_model.py`
- Ionic strength–adjusted run (Davies, 25 °C):
  - `python run_with_ionic_strength_adjustment.py` (defaults: I_ref=0.16, I_new=0.12)
- Outputs (default in `outputs/`):
  - `outputs/full_speciation_all_compositions.csv`
  - `outputs/prediction_summary_by_ratio.csv`

## Product inhibition (HCO3-)

Two inhibition modes are supported in `zn_imidazole_speciation_model.py` (see `CONFIG`):
- `inhibition_mode = "bulk_product"` with `kappa_HCO3_Minv` and `HCO3_M`:
  - Applies Φ = 1/(1 + κ [HCO3-]) as a simple product inhibition factor.
- `inhibition_mode = "feedback"` with `gamma_feedback`:
  - Applies Φ = 1/(1 + γ k_raw), where `k_raw` is the intrinsic inner-sphere rate mix (pre-scale).
  - This captures stronger inhibition as intrinsic activity increases (product accumulation near the site).

Global factor `second_sphere_scale_S` multiplies the final predicted rate after Φ.

### Fit inhibition to observed.xlsx

If you have experimental rates (pH 9) in `Literature/observed.xlsx` (columns: `mim : zinc`, `weighted k`, `SE k`), you can fit the feedback parameter and scale:

- Activate your environment and install deps from `requirements.txt`.
- Run: `python fit_inhibition_from_observed.py`
- Outputs:
  - `outputs/fit_feedback.csv` overlay of observed vs predicted (best-fit γ and S)
  - Console printout with best-fit parameters

## Configuration

Edit `CONFIG` at the top of `zn_imidazole_speciation_model.py`:
- `pH`, `ratios_L_to_Zn`, `Zn_totals_mM`
- Hydrolysis parity mode via `beta_MH1A4_mode` (`calibrate_parity` or `fixed`)
- Kinetic constants `k_MA3_OH`, `k_MA4_OH`
- Output location via `output_dir` and optional `output_prefix`

### Ionic strength adjustment
- Paper conditions: 0.16 M KNO3 at 25 °C (per Appleton & Sarkar).
- To adjust constants to your system (e.g., 0.11–0.12 M), see `ionic_strength_adjust.py` (Davies) and run `run_with_ionic_strength_adjustment.py`.
- This method approximates activity effects from charges; for high accuracy across wider I ranges, SIT/Pitzer parameters would be preferred if available.

Refer to `zn_imidazole_speciation_model.md` for the script explanation and inline comments.
