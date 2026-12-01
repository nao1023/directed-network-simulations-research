#!/usr/bin/env python3
"""μ=(μ1+μ2)/2を保ったSIR/SPIRのR∞比較図を作成する。"""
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
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()

d = pd.read_csv(args.input)
args.output.parent.mkdir(parents=True, exist_ok=True)
font = FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
networks = [x for x in ["ER", "RR", "BA"] if x in set(d.networkType)]
phis = sorted(d.phi.unique())
mu1_values = [0.25, 0.5, 0.75, 1.0, 1.5]
colors = {0.25: "#7b2cbf", 0.5: "#d1495b", 0.75: "#f28e2b",
          1.0: "#59a14f", 1.5: "#00798c"}

fig, axes = plt.subplots(len(phis), len(networks), figsize=(5 * len(networks), 3.8 * len(phis)),
                         sharex=True, sharey=True, squeeze=False, constrained_layout=True)
for row, phi in enumerate(phis):
  for col, network in enumerate(networks):
    ax = axes[row][col]
    q = d[d.networkType.eq(network) & (d.phi.sub(phi).abs() < 1e-9)]
    sir = q[q.model.eq("SIR")].drop_duplicates("P").sort_values("P")
    if not sir.empty:
        ax.plot(sir.P, sir.meanRinf, color="black", lw=2.0, label="SIR (μ=1)")
        ax.fill_between(sir.P, sir.ci95Lower, sir.ci95Upper, color="black", alpha=.10)
    for mu1 in mu1_values:
        sp = q[(q.model.eq("SPIR")) & (q.mu1.sub(mu1).abs() < 1e-9)].sort_values("P")
        if sp.empty:
            continue
        mu2 = 2.0 - mu1
        ax.plot(sp.P, sp.meanRinf, marker="o", ms=3, lw=1.5,
                color=colors[mu1], label=f"SPIR μ₁={mu1:g}, μ₂={mu2:g}")
        ax.fill_between(sp.P, sp.ci95Lower, sp.ci95Upper, color=colors[mu1], alpha=.10)
    ax.set_title(f"{network}, Φ={phi:g}", fontproperties=font)
    ax.set_xlabel("1辺あたり感染確率 P", fontproperties=font)
    ax.set_xlim(0, .9); ax.set_ylim(0, 1.02); ax.grid(ls=":", alpha=.4)
    for item in [ax.xaxis.label, ax.yaxis.label, ax.title]: item.set_fontproperties(font)
for row in range(len(phis)):
    axes[row][0].set_ylabel("平均最終感染割合 R∞", fontproperties=font)
axes[0][0].legend(prop=font, fontsize=8, frameon=False)
fig.suptitle("observerあり：μ=(μ₁+μ₂)/2=1を保ったSIR/SPIR比較（N=100,000、各条件1,000回）",
             fontproperties=font, fontsize=14)
fig.savefig(args.output, dpi=240)
print(args.output.resolve())
