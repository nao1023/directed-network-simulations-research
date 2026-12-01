#!/usr/bin/env python3
"""N=100,000 observer実験から論文Fig. 2--5に対応する比較図を作る。

原論文にだけ存在するvaccination、lambda sweep、配置strategy、構造指標Uを
捏造せず、現在のCSVにある指標へ置き換えたadapted figuresである。
"""

from __future__ import annotations

import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


COLORS = {"ER": "#4C78A8", "BA": "#E45756", "CLUSTERED": "#59A14F"}
MARKERS = {"ER": "o", "BA": "s", "CLUSTERED": "^"}


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 12,
        "legend.fontsize": 10,
        "axes.grid": True,
        "grid.linestyle": ":",
        "grid.linewidth": 0.5,
    })


def line(axis, group, column, label=None, ci=False) -> None:
    network = group["networkType"].iloc[0]
    group = group.sort_values("phi")
    axis.plot(group["phi"], group[column], color=COLORS[network],
              marker=MARKERS[network], linewidth=1.8, markersize=6,
              label=label or network)
    if ci and column == "meanFinalEpidemicFraction":
        axis.fill_between(group["phi"], group["ci95LowerFinalEpidemicFraction"],
                          group["ci95UpperFinalEpidemicFraction"],
                          color=COLORS[network], alpha=0.15)


def panel_label(axis, label: str) -> None:
    axis.text(-0.13, 1.04, f"({label})", transform=axis.transAxes,
              fontsize=13, fontweight="bold")


def make_figure2(summary, raw, output: Path) -> None:
    """介入効果：感染規模、保護割合、大規模流行確率。"""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)
    for network, group in summary.groupby("networkType", sort=False):
        line(axes[0], group, "meanFinalEpidemicFraction", ci=True)
        line(axes[1], group, "meanImmunizedFraction", label=f"{network}: immunized")

    # 全observerは感染対象外なので、phi + observer発動による免疫化率を表示する。
    for network, group in summary.groupby("networkType", sort=False):
        protected = np.minimum(1.0, group["phi"] + group["meanImmunizedFraction"])
        axes[1].plot(group["phi"], protected, color=COLORS[network],
                     marker=MARKERS[network], linestyle="--", alpha=0.8,
                     label=f"{network}: observer + immunized")
    axes[1].plot([0, 0.3], [0, 0.3], color="black", linestyle=":", label=r"observer fraction $\phi$")

    outbreak = (raw.assign(largeOutbreak=raw["finalEpidemicFraction"] >= 0.1)
                .groupby(["networkType", "phi"], as_index=False)["largeOutbreak"].mean())
    for network, group in outbreak.groupby("networkType", sort=False):
        axes[2].plot(group["phi"], group["largeOutbreak"], color=COLORS[network],
                     marker=MARKERS[network], label=network)

    axes[0].set_ylabel(r"Final epidemic size $R_\infty$")
    axes[1].set_ylabel("Protected fraction")
    axes[2].set_ylabel(r"Probability of $R_\infty \geq 0.1$")
    for index, axis in enumerate(axes):
        axis.set_xlabel(r"Observer fraction $\phi$")
        axis.set_ylim(bottom=0)
        axis.legend(frameon=False, fontsize=8)
        panel_label(axis, chr(ord("a") + index))
    fig.suptitle("Adapted Fig. 2 — effect of random observer placement (N=100,000)")
    fig.savefig(output, dpi=300)
    plt.close(fig)


def make_figure3(summary, output: Path) -> None:
    """低・高clusteringネットワークのobserver効果比較。"""
    selected = summary[summary["networkType"].isin(["ER", "CLUSTERED"])]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    for network, group in selected.groupby("networkType", sort=False):
        line(axes[0], group, "meanFinalEpidemicFraction", ci=True)
    pivot = selected.pivot(index="phi", columns="networkType", values="meanFinalEpidemicFraction")
    reduction = pivot["ER"] - pivot["CLUSTERED"]
    axes[1].axhline(0, color="black", linewidth=0.8)
    axes[1].plot(reduction.index, reduction, color="#7A5195", marker="D", linewidth=1.8)
    axes[0].set_ylabel(r"Final epidemic size $R_\infty$")
    axes[1].set_ylabel(r"$R_\infty^{ER}-R_\infty^{clustered}$")
    axes[0].legend(frameon=False)
    for index, axis in enumerate(axes):
        axis.set_xlabel(r"Observer fraction $\phi$")
        panel_label(axis, chr(ord("a") + index))
    axes[0].set_title(r"ER: $C=0.000039$; clustered: $C=0.0958$")
    axes[1].set_title("Additional suppression associated with clustering")
    fig.suptitle(r"Adapted Fig. 3 — clustering comparison at fixed $\lambda=\mu=1$")
    fig.savefig(output, dpi=300)
    plt.close(fig)


def make_figure4(summary, output: Path) -> None:
    """原論文の3-panel比較に対応し、各networkを個別panelで表示する。"""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), sharey=True, constrained_layout=True)
    for index, network in enumerate(["ER", "BA", "CLUSTERED"]):
        group = summary[summary["networkType"] == network]
        line(axes[index], group, "meanFinalEpidemicFraction", ci=True)
        axes[index].set_title(network)
        axes[index].set_xlabel(r"Observer fraction $\phi$")
        panel_label(axes[index], chr(ord("a") + index))
        axes[index].legend(["random observer"], frameon=False)
    axes[0].set_ylabel(r"Final epidemic size $R_\infty$")
    fig.suptitle("Adapted Fig. 4 — random observer placement across network models")
    fig.savefig(output, dpi=300)
    plt.close(fig)


def make_figure5(summary, output: Path) -> None:
    """ER基準の感染規模比と、介入結果を特徴づける観測量。"""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    pivot = summary.pivot(index="phi", columns="networkType", values="meanFinalEpidemicFraction")
    for network in ["BA", "CLUSTERED"]:
        axes[0].plot(pivot.index, pivot[network] / pivot["ER"], color=COLORS[network],
                     marker=MARKERS[network], label=f"{network} / ER")
    for network, group in summary.groupby("networkType", sort=False):
        line(axes[1], group, "meanImmunizedFraction")
        line(axes[2], group, "meanPeakInfectedFraction")
    axes[0].axhline(1, color="black", linestyle=":")
    axes[0].set_ylabel(r"Ratio of mean $R_\infty$")
    axes[1].set_ylabel("Mean immunized fraction")
    axes[2].set_ylabel("Mean peak infected fraction")
    for index, axis in enumerate(axes):
        axis.set_xlabel(r"Observer fraction $\phi$")
        axis.legend(frameon=False)
        panel_label(axis, chr(ord("a") + index))
    fig.suptitle("Adapted Fig. 5 — relative suppression and intervention outcomes")
    fig.savefig(output, dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    raw = pd.read_csv(args.raw)
    summary = pd.read_csv(args.summary)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    configure_style()
    make_figure2(summary, raw, args.output_dir / "figure2_adapted.png")
    make_figure3(summary, args.output_dir / "figure3_adapted.png")
    make_figure4(summary, args.output_dir / "figure4_adapted.png")
    make_figure5(summary, args.output_dir / "figure5_adapted.png")
    for number in range(2, 6):
        print((args.output_dir / f"figure{number}_adapted.png").resolve())


if __name__ == "__main__":
    main()
