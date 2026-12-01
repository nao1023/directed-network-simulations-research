#!/usr/bin/env python3
"""ER/RR/BA通常SIR検証結果と理論転移点を描画する。"""
from pathlib import Path
import argparse
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--input", type=Path, default=ROOT/"copy/ordinary_sir_network_validation/results.csv")
parser.add_argument("--output", type=Path, default=ROOT/"copy/ordinary_sir_network_validation/ordinary_sir_validation.png")
args = parser.parse_args()

d = pd.read_csv(args.input)
font = FontProperties(fname="/System/Library/Fonts/AppleSDGothicNeo.ttc")
plt.rcParams["font.family"] = font.get_name()
N = int(d["N"].iloc[0])
runs = int(d["runs"].iloc[0])
colors = {"ER": "#1f77b4", "RR": "#2ca02c", "BA": "#d62728"}
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True)
for network in ["ER", "RR", "BA"]:
    q = d[d.network == network].sort_values("lambda")
    c = colors[network]
    tc = q.theoryLambdaC.iloc[0]
    axes[0].plot(q["lambda"], q.meanRinf, color=c, lw=2, label=f"{network} (理論 λc={tc:.3f})")
    axes[0].fill_between(q["lambda"], (q.meanRinf-q.sdRinf).clip(lower=0),
                         q.meanRinf+q.sdRinf, color=c, alpha=.10)
    axes[0].axvline(tc, color=c, ls="--", alpha=.65)
    axes[1].plot(q["lambda"], q.outbreakProbability, color=c, lw=2, label=network)
    axes[1].axvline(tc, color=c, ls="--", alpha=.65)
axes[0].set_xlabel("感染率 λ（μ=1）")
axes[0].set_ylabel("平均最終感染割合 R∞")
axes[1].set_xlabel("感染率 λ（μ=1）")
axes[1].set_ylabel("大流行確率（R∞≥0.01）")
axes[0].set_title("通常SIR：最終感染規模")
axes[1].set_title("通常SIR：大流行確率")
for ax in axes:
    ax.set_xlim(float(d["lambda"].min()), float(d["lambda"].max()))
    ax.set_ylim(bottom=0)
    ax.grid(alpha=.25)
axes[0].legend(fontsize=9)
axes[1].legend()
fig.suptitle(f"ER・RR・BA network / ordinary SIR (N={N:,}, {runs:,} runs per λ)", fontsize=14)
args.output.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(args.output, dpi=240)
fig.savefig(args.output.with_suffix(".pdf"))
plt.close(fig)
print(args.output)
