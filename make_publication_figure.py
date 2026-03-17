"""
Publication figure: Observed vs predicted rate constants with speciation breakdown.

Two-panel figure:
  Top:    k_obs (markers + error bars) vs k_pred (smooth line), with [L]_free on right y-axis
  Bottom: Stacked area showing active species fractions (MA2-OH, MA3-OH, MA4-OH)

All data computed from the speciation model at pH 9.00 with explicit MH-1A3.
"""
from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from pathlib import Path
from dataclasses import replace

from speciation.config import DEFAULT_CONFIG, build_inputs
from speciation.solver import solve_free_ligand
from speciation.thermodynamics import species_fractions

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic",
    "mathtext.bf": "Times New Roman:bold",
    "font.size": 12,
    "text.color": "black",
    "axes.labelcolor": "black",
    "xtick.color": "black",
    "ytick.color": "black",
})


def compute_data(pKa_MA3=None, pKa_MA4=None):
    """Run model on a dense grid for smooth curves, plus the discrete observed points."""
    cfg = dict(DEFAULT_CONFIG)
    inp = build_inputs(cfg, KI_override=0.0)

    # Override pKa-derived betas if requested
    if pKa_MA3 is not None:
        log_beta_MA3 = sum(cfg["logK_stepwise"][:3])  # 6.600
        lb = log_beta_MA3 - pKa_MA3
        inp = replace(inp, log_beta_MH1A3=lb, beta_MH1A3=10.0**lb)
    if pKa_MA4 is not None:
        log_beta_MA4 = sum(cfg["logK_stepwise"][:4])  # 9.214
        lb = log_beta_MA4 - pKa_MA4
        inp = replace(inp, log_beta_MH1A4=lb, beta_MH1A4=10.0**lb)

    Zn_totals = cfg["Zn_totals_mM"]

    # Dense grid for smooth predicted curve
    ratios_dense = np.concatenate([
        np.linspace(2.5, 15, 80),
        np.linspace(15, 50, 80),
        np.linspace(50, 100, 60),
        np.linspace(100, 270, 60),
    ])
    ratios_dense = np.unique(ratios_dense)

    def avg_over_Zn(ratio):
        k_list, f2_list, f3_list, f4_list, Lfree_list = [], [], [], [], []
        for Zn_mM in Zn_totals:
            M_tot = Zn_mM * 1e-3
            L_tot = ratio * M_tot
            L_free = solve_free_ligand(M_tot, L_tot, inp)
            f, _ = species_fractions(L_free, inp)
            f2_oh = f[2] * inp.theta_OH
            f3_oh = f[7]
            f4_oh = f[8]
            k = inp.k_MA2_OH * f2_oh + inp.k_MA3_OH * f3_oh + inp.k_MA4_OH * f4_oh
            k_list.append(k)
            f2_list.append(f2_oh)
            f3_list.append(f3_oh)
            f4_list.append(f4_oh)
            Lfree_list.append(L_free * 1e3)
        return (np.mean(k_list), np.mean(f2_list), np.mean(f3_list),
                np.mean(f4_list), np.mean(Lfree_list))

    k_dense, f2_dense, f3_dense, f4_dense, Lfree_dense = [], [], [], [], []
    for r in ratios_dense:
        k, f2, f3, f4, Lf = avg_over_Zn(r)
        k_dense.append(k)
        f2_dense.append(f2)
        f3_dense.append(f3)
        f4_dense.append(f4)
        Lfree_dense.append(Lf)

    return (ratios_dense,
            np.array(k_dense), np.array(f2_dense), np.array(f3_dense),
            np.array(f4_dense), np.array(Lfree_dense),
            cfg, inp)


def make_figure(pKa_MA4=None, out_name="figure_speciation_vs_observed_newpKa"):
    (ratios_dense, k_dense, f2_dense, f3_dense, f4_dense, Lfree_dense,
     cfg, inp) = compute_data(pKa_MA4=pKa_MA4)

    obs_k = cfg["observed_k"]
    obs_se = cfg["observed_se"]
    obs_ratios = sorted(obs_k.keys())
    obs_y = np.array([obs_k[r] for r in obs_ratios])
    obs_err = np.array([obs_se[r] for r in obs_ratios])

    # Greyscale palette
    c_pred   = "#000000"
    c_obs    = "#444444"
    c_Lfree  = "#999999"
    c_MA2OH  = "#D0D0D0"
    c_MA3OH  = "#909090"
    c_MA4OH  = "#505050"

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(7.0, 7.5), sharex=True,
        gridspec_kw={"height_ratios": [1.6, 1], "hspace": 0.08},
    )

    # Top panel: rate constants
    ax_top.plot(ratios_dense, k_dense, color=c_pred, linewidth=2.2, zorder=3,
                label=r"$k_{\mathrm{pred}}$ (speciation model)")
    ax_top.errorbar(obs_ratios, obs_y, yerr=obs_err,
                    fmt="o", ms=6, color=c_obs, capsize=3, capthick=1.2,
                    elinewidth=1.2, zorder=5, markerfacecolor="white",
                    markeredgecolor=c_obs, markeredgewidth=1.2,
                    label=r"$k_{\mathrm{obs}}$ (\u00b1SE)")

    ax_top.set_ylabel(r"$k_{\mathrm{cat}}$  (M$^{-1}$  s$^{-1}$)")
    ax_top.set_ylim(bottom=0, top=max(max(obs_y + obs_err), max(k_dense)) + 300)

    ax_r = ax_top.twinx()
    ax_r.plot(ratios_dense, Lfree_dense, color=c_Lfree, linewidth=1.4,
              linestyle="--", alpha=0.8, zorder=2,
              label=r"[L]$_{\mathrm{free}}$ (mM)")
    ax_r.set_ylabel(r"[L]$_{\mathrm{free}}$  (mM)")
    ax_r.tick_params(axis="y", colors="black")
    ax_r.spines["right"].set_color("black")

    lines1, labels1 = ax_top.get_legend_handles_labels()
    lines2, labels2 = ax_r.get_legend_handles_labels()
    ax_top.legend(lines1 + lines2, labels1 + labels2,
                  loc="upper right", framealpha=0.9)

    ax_top.text(0.02, 0.95, "A", transform=ax_top.transAxes,
                fontweight="bold", va="top")

    # Bottom panel: active species fractions (stacked)
    ax_bot.fill_between(ratios_dense, 0, f2_dense * 100,
                        facecolor=c_MA2OH, edgecolor="black", linewidth=0.3,
                        hatch="...", alpha=0.9, label=r"[ZnL$_2$(OH)]$^+$")
    ax_bot.fill_between(ratios_dense, f2_dense * 100, (f2_dense + f3_dense) * 100,
                        facecolor=c_MA3OH, edgecolor="black", linewidth=0.3,
                        hatch="///", alpha=0.9, label=r"[ZnL$_3$(OH)]$^+$")
    ax_bot.fill_between(ratios_dense, (f2_dense + f3_dense) * 100,
                        (f2_dense + f3_dense + f4_dense) * 100,
                        facecolor=c_MA4OH, edgecolor="black", linewidth=0.3,
                        hatch="", alpha=0.9, label=r"[ZnL$_4$(OH)]$^+$")

    ax_bot.set_xlabel("Ligand : Zn molar ratio")
    ax_bot.set_ylabel("Active species (% of total Zn)")
    ax_bot.set_xscale("log")
    ax_bot.set_xlim(2.5, 270)
    ax_bot.set_ylim(0, 65)

    ax_bot.xaxis.set_major_formatter(ScalarFormatter())
    ax_bot.set_xticks([3, 4, 10, 15, 25, 50, 75, 100, 175, 250])
    ax_bot.xaxis.set_minor_formatter(plt.NullFormatter())

    ax_bot.legend(loc="upper right", framealpha=0.9)
    ax_bot.text(0.02, 0.95, "B", transform=ax_bot.transAxes,
                fontweight="bold", va="top")

    for ax in (ax_top, ax_bot):
        ax.grid(True, which="major", alpha=0.2, linewidth=0.5)

    fig.align_ylabels([ax_top, ax_bot])
    fig.tight_layout()

    out_path = Path("outputs") / f"{out_name}.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=600, bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    p1 = make_figure(pKa_MA4=None, out_name="baseline_figure_3_16")
    print(f"Wrote: {p1}")
    print(f"Wrote: {p1.with_suffix('.pdf')}")

    p2 = make_figure(pKa_MA4=9.12, out_name="figure_3_16_9.12")
    print(f"Wrote: {p2}")
    print(f"Wrote: {p2.with_suffix('.pdf')}")
