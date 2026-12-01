#!/usr/bin/env python3
"""P→I発症率を変えたobserver下SIR/SPIR比較を作図する。"""
from pathlib import Path
import argparse
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

parser = argparse.ArgumentParser()
parser.add_argument("--input", type=Path, required=True)
parser.add_argument("--output-dir", type=Path)
args = parser.parse_args()
source = args.input.resolve()
out = args.output_dir.resolve() if args.output_dir else source.parent
out.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(source)
font = FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
colors = {"SIR": "#1565c0", "SPIR": "#d1495b"}
networks = ["ER", "RR", "BA"]
onsets = sorted(d.loc[d.model == "SPIR", "mu1"].unique(), reverse=True)

def style(ax):
    for obj in [ax.xaxis.label, ax.yaxis.label, ax.title]:
        obj.set_fontproperties(font)
    ax.grid(ls=":", alpha=.4)

for phi in sorted(d.phi.unique()):
    fig, axes = plt.subplots(len(onsets), 3, figsize=(13, 3.5*len(onsets)),
                             sharex=True, sharey=True, squeeze=False,
                             constrained_layout=True)
    for row, onset in enumerate(onsets):
        for col, network in enumerate(networks):
            ax = axes[row, col]
            for model in ["SIR", "SPIR"]:
                target_onset = 1.0 if model == "SIR" else onset
                q = d[(d.networkType == network) & (d.model == model) &
                      (d.phi.round(8) == round(phi, 8)) &
                      (d.mu1.round(8) == round(target_onset, 8))].sort_values("P")
                # SIRは各onsetで同一条件を再計算した重複行がある場合、Pごとに平均化する。
                q = q.groupby("P", as_index=False).agg(
                    meanRinf=("meanRinf", "mean"), ci95Lower=("ci95Lower", "mean"),
                    ci95Upper=("ci95Upper", "mean"))
                ax.plot(q.P, q.meanRinf, color=colors[model], marker="o", ms=3,
                        label=model)
                ax.fill_between(q.P, q.ci95Lower, q.ci95Upper,
                                color=colors[model], alpha=.13)
            ax.set_title(f"{network}  μ₁={onset:.1f}")
            ax.set_xlabel("1辺あたり感染確率 P")
            if col == 0:
                ax.set_ylabel("平均最終感染割合 R∞")
            style(ax)
    axes[0, 0].legend(prop=font, frameon=False)
    n, runs = int(d.N.iloc[0]), int(d.runs.iloc[0])
    fig.suptitle(f"発症率μ₁によるすり抜け効果（Φ={phi:.2f}, N={n:,}, {runs:,} runs/条件）",
                 fontproperties=font, fontsize=16)
    fig.savefig(out/f"onset_sweep_phi_{phi:.2f}.png", dpi=240)
    plt.close(fig)

# SPIR-SIR差を一枚に集約する。
fig, axes = plt.subplots(3, 3, figsize=(13, 10.5), sharex=True, sharey=True,
                         constrained_layout=True)
for row, phi in enumerate(sorted(d.phi.unique())):
    for col, network in enumerate(networks):
        ax = axes[row, col]
        sir = d[(d.networkType == network) & (d.model == "SIR") &
                (d.phi.round(8) == round(phi, 8))].groupby("P").mean(numeric_only=True)
        for onset in onsets:
            spir = d[(d.networkType == network) & (d.model == "SPIR") &
                     (d.phi.round(8) == round(phi, 8)) &
                     (d.mu1.round(8) == round(onset, 8))].set_index("P")
            delta = spir.meanRinf - sir.meanRinf
            ax.plot(delta.index, delta, marker="o", ms=2.5, label=f"μ₁={onset:.1f}")
        ax.axhline(0, color="#777", ls="--", lw=1)
        ax.set_title(f"{network}  Φ={phi:.2f}")
        ax.set_xlabel("1辺あたり感染確率 P")
        if col == 0:
            ax.set_ylabel("R∞差（SPIR−SIR）")
        style(ax)
axes[0, 0].legend(prop=font, frameon=False)
fig.suptitle("発症率を下げたときのSPIRすり抜け効果",
             fontproperties=font, fontsize=16)
fig.savefig(out/"onset_sweep_difference.png", dpi=240)
plt.close(fig)
