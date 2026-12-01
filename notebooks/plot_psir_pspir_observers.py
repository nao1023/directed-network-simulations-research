#!/usr/bin/env python3
"""ランダムobserver下の等transmissibility SIR/SPIR比較を作図する。"""
from pathlib import Path
import argparse
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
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
networks = [x for x in ["ER", "RR", "BA"] if x in set(d.networkType)]
phis = sorted(d.phi.unique())

def style(ax):
    for obj in [ax.xaxis.label, ax.yaxis.label, ax.title]:
        obj.set_fontproperties(font)
    ax.grid(ls=":", alpha=.4)

fig, axes = plt.subplots(len(phis), len(networks), figsize=(13, 3.4*len(phis)),
                         sharex=True, sharey=True, squeeze=False, constrained_layout=True)
for row, phi in enumerate(phis):
    for col, network in enumerate(networks):
        ax = axes[row, col]
        for model in ["SIR", "SPIR"]:
            q = d[(d.networkType == network) & (d.model == model) &
                  (d.phi.round(10) == round(phi, 10))].sort_values("P")
            ax.plot(q.P, q.meanRinf, color=colors[model], marker="o", ms=3, label=model)
            ax.fill_between(q.P, q.ci95Lower, q.ci95Upper,
                            color=colors[model], alpha=.13)
        ax.set_title(f"{network}  Φ={phi:.2f}")
        ax.set_xlabel("1辺あたり感染確率 P")
        if col == 0:
            ax.set_ylabel("平均最終感染割合 R∞")
        style(ax)
axes[0, 0].legend(prop=font, frameon=False)
n, runs = int(d.N.iloc[0]), int(d.runs.iloc[0])
fig.suptitle(f"ランダムobserver下のSIR/SPIR比較（N={n:,}、{runs:,} runs/条件）",
             fontproperties=font, fontsize=16)
fig.savefig(out/"observer_psir_pspir_rinf_comparison.png", dpi=240)

fig, axes = plt.subplots(len(phis), len(networks), figsize=(13, 3.4*len(phis)),
                         sharex=True, sharey=True, squeeze=False, constrained_layout=True)
for row, phi in enumerate(phis):
    for col, network in enumerate(networks):
        ax = axes[row, col]
        for model in ["SIR", "SPIR"]:
            q = d[(d.networkType == network) & (d.model == model) &
                  (d.phi.round(10) == round(phi, 10))].sort_values("P")
            ax.plot(q.P, q.meanImmunizedFraction, color=colors[model], marker="o", ms=3,
                    label=model)
        ax.set_title(f"{network}  Φ={phi:.2f}")
        ax.set_xlabel("1辺あたり感染確率 P")
        if col == 0:
            ax.set_ylabel("平均免疫化割合")
        style(ax)
axes[0, 0].legend(prop=font, frameon=False)
fig.suptitle("observer介入によって免疫化されたノードの割合",
             fontproperties=font, fontsize=16)
fig.savefig(out/"observer_immunized_fraction.png", dpi=240)
