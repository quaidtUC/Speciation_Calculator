"""Plotting routines for overlay figures and sensitivity analysis."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from speciation.kinetics import damping_logistic_L


def plot_overlays(
    summary: pd.DataFrame, cfg: Dict, out_dir: Path
) -> List[Path]:
    """Generate progressive overlay plots comparing predicted vs observed rates."""
    out_dir.mkdir(parents=True, exist_ok=True)
    obs = cfg.get("observed_k", {})
    se = cfg.get("observed_se", {})
    x = summary["L:Zn"].values
    files = []

    stages = [
        ("overlay_stage1_speciation.png", "Speciation only",
         summary["k_spec"].values),
        ("overlay_stage2_inhib_no_aq.png", "Speciation + initial-rate inhibition",
         summary["k_inhib_no_aq"].values),
        ("overlay_stage3_inhib_with_aq.png", "Stage 3: + logistic damping",
         summary["k_final"].values),
        ("overlay_stage4_mass_action.png", "Stage 4: + mass-action damping",
         summary["k_final_mass_action"].values),
    ]

    y_obs = np.array([obs.get(float(r), np.nan) for r in x])
    yerr = np.array([se.get(float(r), np.nan) for r in x])

    for fname, title, y_pred in stages:
        fig, ax = plt.subplots(figsize=(7.8, 4.6))
        ax.errorbar(
            x, y_obs, yerr=yerr, fmt="o", ms=6, capsize=3,
            label="Observed (\u00b1SE)", zorder=5,
        )
        ax.plot(x, y_pred, label=title, linewidth=2.4)
        ax.set_xscale("log")
        ax.set_xlabel("Ligand : Zn ratio")
        ax.set_ylabel("Second-order rate constant  k  (M$^{-1}$ s$^{-1}$)")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.25)

        if fname in {
            "overlay_stage3_inhib_with_aq.png",
            "overlay_stage4_mass_action.png",
        }:
            ax2 = ax.twinx()
            ax2.plot(
                x, summary["L_free_mM"].values,
                color="tab:gray", linestyle="--", marker="s",
                label="Free [L] (mM)",
            )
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


def plot_sensitivity_overlay(
    summary_base: pd.DataFrame,
    summary_var: pd.DataFrame,
    out_dir: Path,
    filename: str,
    title: str,
    obs: Dict[float, float],
    se: Dict[float, float],
) -> None:
    """Plot baseline vs variant model predictions for sensitivity analysis."""
    stage_defs = [
        ("Speciation", "k_spec", "C0", "C0"),
        ("+ Inhibition", "k_inhib_no_aq", "C1", "C1"),
        ("Final", "k_final", "C3", "C3"),
    ]
    x = summary_base["L:Zn"].values

    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    for label, col, base_color, var_color in stage_defs:
        ax.plot(
            x, summary_base[col].values,
            linestyle="--", color=base_color, label=f"{label} (baseline)",
        )
        ax.plot(
            x, summary_var[col].values,
            linestyle="-", color=var_color, label=f"{label} (variant)",
        )

    if obs:
        y_obs = np.array([obs.get(float(r), np.nan) for r in x])
        yerr = (
            np.array([se.get(float(r), np.nan) for r in x]) if se else None
        )
        ax.errorbar(
            x, y_obs, yerr=yerr, fmt="o", ms=6, capsize=3,
            color="k", label="Observed",
        )

    ax.set_xscale("log")
    ax.set_xlabel("Ligand : Zn ratio")
    ax.set_ylabel("Second-order rate constant  k  (M$^{-1}$ s$^{-1}$)")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / filename, dpi=300)
    plt.close(fig)
