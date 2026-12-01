#!/usr/bin/env python3
"""SIR/SPIR observer実験のsummary CSVからFig.1--8を生成する。"""

from __future__ import annotations
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

COLORS = {"SIR": "#4C78A8", "SPIR": "#E45756",
          "ER": "#4C78A8", "BA": "#E45756", "CLUSTERED": "#59A14F"}
MARKERS = {"SIR": "o", "SPIR": "s", "ER": "o", "BA": "s", "CLUSTERED": "^"}


def style() -> None:
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm",
                         "font.size": 12, "axes.grid": True,
                         "grid.linestyle": ":", "grid.linewidth": 0.5})


def draw(axis, group, x, category, label) -> None:
    group = group.sort_values(x)
    axis.plot(group[x], group["meanFinalRecoveredFraction"],
              color=COLORS[category], marker=MARKERS[category], markevery=10,
              markersize=4, linewidth=1.8, label=label)
    axis.fill_between(group[x], group["ci95Lower"], group["ci95Upper"],
                      color=COLORS[category], alpha=0.14)


def phi_figure(data, network, number, output_dir) -> None:
    fig, axis = plt.subplots(figsize=(7, 5), constrained_layout=True)
    selected = data[data.networkType == network]
    for model in ["SIR", "SPIR"]:
        draw(axis, selected[selected.model == model], "phi", model, model)
    axis.set_xlim(0, 1); axis.set_ylim(bottom=0)
    axis.set_xlabel(r"Observer fraction $\phi$")
    axis.set_ylabel(r"Final epidemic size $R_\infty$")
    axis.set_title(f"Fig. {number}: {network}, " + r"$\lambda=1$, equal mean infectious duration")
    axis.legend(frameon=False)
    fig.savefig(output_dir / f"fig{number}_{network.lower()}_phi.png", dpi=300)
    plt.close(fig)


def lambda_figure(data, model, phi, number, output_dir) -> None:
    fig, axis = plt.subplots(figsize=(7, 5), constrained_layout=True)
    selected = data[(data.model == model) & (data.phi.round(8) == phi)]
    for network in ["ER", "BA", "CLUSTERED"]:
        draw(axis, selected[selected.networkType == network], "lambda", network, network)
    axis.set_xlim(0, 4); axis.set_ylim(bottom=0)
    axis.set_xlabel(r"Transmission rate $\lambda$")
    axis.set_ylabel(r"Final epidemic size $R_\infty$")
    axis.set_title(f"Fig. {number}: {model}, " + rf"$\phi={phi}$, equal mean infectious duration")
    axis.legend(frameon=False)
    fig.savefig(output_dir / f"fig{number}_{model.lower()}_phi{phi:.1f}_lambda.png", dpi=300)
    plt.close(fig)


def alpha_figure(alpha_data, phi_data, output_dir) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True, constrained_layout=True)
    for axis, phi in zip(axes, [0.1, 0.3]):
        selected = alpha_data[alpha_data.phi.round(8) == phi]
        for network in ["ER", "BA", "CLUSTERED"]:
            group = selected[selected.networkType == network].sort_values("alpha")
            axis.plot(group["alpha"], group["meanFinalRecoveredFraction"],
                      color=COLORS[network], marker=MARKERS[network], linewidth=1.8,
                      label=f"{network}: SPIR")
            axis.fill_between(group["alpha"], group["ci95Lower"], group["ci95Upper"],
                              color=COLORS[network], alpha=0.14)
            sir = phi_data[(phi_data.networkType == network)
                           & (phi_data.model == "SIR")
                           & (phi_data.phi.round(8) == phi)]["meanFinalRecoveredFraction"]
            if not sir.empty:
                axis.axhline(sir.iloc[0], color=COLORS[network], linestyle=":", alpha=0.75)
        axis.set_xscale("log")
        axis.set_xlabel(r"Onset rate $\alpha$")
        axis.set_title(rf"$\phi={phi}$, $\lambda=1$")
        axis.legend(frameon=False, fontsize=9)
    axes[0].set_ylabel(r"Final epidemic size $R_\infty$")
    fig.suptitle("Fig. 8: changing the P/I time allocation with E[P]+E[I]=1\n"
                 "Dotted lines: corresponding SIR means")
    fig.savefig(output_dir / "fig8_spir_alpha.png", dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--phi-summary", type=Path, required=True)
    parser.add_argument("--lambda-summary", type=Path, required=True)
    parser.add_argument("--alpha-summary", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    phi = pd.read_csv(args.phi_summary)
    lam = pd.read_csv(args.lambda_summary)
    alpha = pd.read_csv(args.alpha_summary) if args.alpha_summary else None
    args.output_dir.mkdir(parents=True, exist_ok=True)
    style()
    phi_figure(phi, "ER", 1, args.output_dir)
    phi_figure(phi, "BA", 2, args.output_dir)
    phi_figure(phi, "CLUSTERED", 3, args.output_dir)
    lambda_figure(lam, "SIR", 0.1, 4, args.output_dir)
    lambda_figure(lam, "SIR", 0.3, 5, args.output_dir)
    lambda_figure(lam, "SPIR", 0.1, 6, args.output_dir)
    lambda_figure(lam, "SPIR", 0.3, 7, args.output_dir)
    if alpha is not None:
        alpha_figure(alpha, phi, args.output_dir)
    for path in sorted(args.output_dir.glob("fig*.png")):
        print(path.resolve())


if __name__ == "__main__":
    main()
