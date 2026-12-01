#!/usr/bin/env python3
"""SPIRの発症率間に残る小さな差を直接比較・拡大表示する。"""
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
sp = d[d.model == "SPIR"].copy()
font = FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
colors = {.8: "#1565c0", .6: "#f28e2b", .4: "#2ca02c"}

def style(ax):
    for obj in [ax.xaxis.label, ax.yaxis.label, ax.title]:
        obj.set_fontproperties(font)
    ax.grid(ls=":", alpha=.4)

fig, axes = plt.subplots(3, 3, figsize=(13, 10.5), sharex=True, sharey=True,
                         constrained_layout=True)
for row, phi in enumerate([.05, .10, .30]):
    for col, network in enumerate(["ER", "RR", "BA"]):
        ax = axes[row, col]
        for onset in [.8, .6, .4]:
            q = sp[(sp.networkType == network) & (sp.phi.round(2) == phi) &
                   (sp.mu1.round(2) == onset)].sort_values("P")
            ax.plot(q.P, q.meanRinf, marker="o", ms=2.8, color=colors[onset],
                    label=f"μ₁={onset:.1f}")
        ax.set_title(f"{network}  Φ={phi:.2f}")
        ax.set_xlabel("1辺あたり感染確率 P")
        if col == 0:
            ax.set_ylabel("SPIRの平均R∞")
        style(ax)
axes[0, 0].legend(prop=font, frameon=False)
fig.suptitle("SPIR発症率の直接比較（同じPに調整）", fontproperties=font, fontsize=16)
fig.savefig(out/"onset_rates_spir_direct_overlay.png", dpi=240)
plt.close(fig)

fig, axes = plt.subplots(3, 3, figsize=(13, 10.5), sharex=True, sharey=True,
                         constrained_layout=True)
summary = []
for row, phi in enumerate([.05, .10, .30]):
    for col, network in enumerate(["ER", "RR", "BA"]):
        ax = axes[row, col]
        low = sp[(sp.networkType == network) & (sp.phi.round(2) == phi) &
                 (sp.mu1.round(2) == .4)].set_index("P")
        high = sp[(sp.networkType == network) & (sp.phi.round(2) == phi) &
                  (sp.mu1.round(2) == .8)].set_index("P")
        delta = low.meanRinf - high.meanRinf
        ax.axhline(0, color="#777", ls="--", lw=1)
        ax.plot(delta.index, delta, "o-", ms=3, color="#7b1fa2")
        ax.set_title(f"{network}  Φ={phi:.2f}")
        ax.set_xlabel("1辺あたり感染確率 P")
        if col == 0:
            ax.set_ylabel("R∞(μ₁=0.4)−R∞(μ₁=0.8)")
        style(ax)
        for probability, value in delta.items():
            summary.append([network, phi, probability, value])
fig.suptitle("発症率低下による純増分の拡大表示", fontproperties=font, fontsize=16)
fig.savefig(out/"onset_rate_04_minus_08_zoom.png", dpi=240)
plt.close(fig)
pd.DataFrame(summary, columns=["networkType", "phi", "P", "deltaRinf_04_minus_08"])\
  .to_csv(out/"onset_rate_04_minus_08.csv", index=False)
