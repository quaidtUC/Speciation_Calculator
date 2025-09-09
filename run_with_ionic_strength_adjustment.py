from __future__ import annotations
"""
Use ionic-strength-adjusted constants (Davies, 25 °C) to run the Zn–methylimidazole model.

It reads the literature constants at I_ref=0.16 M KNO3 and adjusts them to I_new, then
invokes the existing model to produce outputs into an I-specific subfolder.
"""
from copy import deepcopy
from pathlib import Path
from typing import Dict

import ionic_strength_adjust as isa
import zn_imidazole_speciation_model as model


# Configure ionic strengths
I_REF = 0.16  # literature conditions (Appleton & Sarkar), 0.16 M KNO3 at 25 °C
I_NEW = 0.12  # your system (set to 0.11–0.12 as needed)


def build_adjusted_config(cfg: Dict, I_ref: float, I_new: float) -> Dict:
    cfg2 = deepcopy(cfg)

    logK_stepwise = list(cfg2["logK_stepwise"])  # stepwise K1..K6
    log_beta_MH1A4 = float(cfg2["log_beta_MH2A4"])  # temporary safety; corrected below
    # Correct: read the fixed hydrolysis betas from cfg (respecting mode)
    if cfg2.get("beta_MH1A4_mode", "fixed") == "fixed":
        log_beta_MH1A4 = float(cfg2["log_beta_MH1A4_fixed"])
    else:
        # If user had parity calibration on, we recompute it AFTER shifting MA4 beta implicitly;
        # but since Davies gives ~0 shift for stepwise ligand additions, parity remains valid.
        # Here, use the computed effective in model.build_inputs.
        inp = model.build_inputs(cfg2)
        log_beta_MH1A4 = float(inp.log_beta_MH1A4)

    log_beta_MH2A4 = float(cfg2["log_beta_MH2A4"])

    adj_logK, adj_b1, adj_b2 = isa.adjust_constants(
        logK_stepwise, log_beta_MH1A4, log_beta_MH2A4, I_ref, I_new
    )

    cfg2["logK_stepwise"] = adj_logK
    # Lock hydrolysis to adjusted fixed values (best practice: explicit)
    cfg2["beta_MH1A4_mode"] = "fixed"
    cfg2["log_beta_MH1A4_fixed"] = adj_b1
    cfg2["log_beta_MH2A4"] = adj_b2

    # Direct outputs into a dedicated folder and prefix
    cfg2["output_dir"] = f"outputs/I{I_new:.2f}"
    cfg2["output_prefix"] = ""

    return cfg2


if __name__ == "__main__":
    print(f"Adjusting constants from I={I_REF:.2f} M to I={I_NEW:.2f} M (Davies, 25 °C)")
    cfg_adj = build_adjusted_config(model.CONFIG, I_REF, I_NEW)
    model.print_effective_constants(cfg_adj)
    full, summary = model.run_model(cfg_adj)
    full_path, summary_path = model.write_outputs(full, summary, cfg_adj)
    print("\n=== FILES WRITTEN (I-adjusted) ===")
    print("Full table :", full_path)
    print("Summary    :", summary_path)

