#!/usr/bin/env python
"""
Entry point: run the speciation model with ionic-strength corrections.

Three corrections applied relative to the default configuration:
  1. pKa self-consistency with Appleton & Sarkar Table 2 beta values
  2. Ionic strength adjustment (Davies equation, I = 0.16 -> 0.125 M)
  3. Output routed to outputs_corrected/
"""

import copy

from speciation.config import DEFAULT_CONFIG
from speciation.runner import run_model

CORRECTED_CONFIG = copy.deepcopy(DEFAULT_CONFIG)

# pKa derived from Table 2: log beta(MA4) - log beta(MH-1A4) = 9.214 - 0.157 = 9.057
CORRECTED_CONFIG["pKa_M_OH2"] = 9.057

# Ionic strength correction (Davies equation, 25 C)
CORRECTED_CONFIG["ionic_strength"] = {
    "enable": True,
    "I_ref": 0.16,      # Appleton & Sarkar: 0.16 M KNO3
    "I_exp": 0.125,     # post-mixing: 0.1 M NaClO4 + ~0.025 M from AMPSO
}

CORRECTED_CONFIG["output_dir"] = "outputs_corrected"

if __name__ == "__main__":
    run_model(CORRECTED_CONFIG)
