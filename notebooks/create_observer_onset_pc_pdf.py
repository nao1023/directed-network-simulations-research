#!/usr/bin/env python3
"""observerありR∞曲線から数値的な立ち上がりPcをまとめる。"""
from pathlib import Path
import argparse
import math
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--input", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()

d = pd.read_csv(args.input)
font = FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
networks = [x for x in ["ER", "RR", "BA"] if x in set(d.networkType)]
phis = sorted(d.phi.unique())
mu1s = sorted(d.loc[d.model.eq("SPIR"), "mu1"].unique())

def pc_crossing(q, level):
    q = q.sort_values("P")
    prev = None
    for row in q.itertuples():
        y = float(row.meanRinf)
        x = float(row.P)
        if y >= level:
            if prev is None or float(prev.meanRinf) >= level:
                return x
            x0, y0 = float(prev.P), float(prev.meanRinf)
            if y == y0:
                return x
            return x0 + (level - y0) * (x - x0) / (y - y0)
        prev = row
    return math.nan

rows = []
for network in networks:
    for phi in phis:
        for model in ["SIR", "SPIR"]:
            q0 = d[(d.networkType == network) & (d.model == model) &
                   (d.phi.sub(phi).abs() < 1e-9)]
            groups = [("SIR", 1.0, q0)] if model == "SIR" else [
                ("SPIR", float(mu), q0[q0.mu1.sub(mu).abs() < 1e-9]) for mu in mu1s]
            for label, mu1, q in groups:
                # 初期感染者1人は、感染拡大がなくても最終的にRになるため残る。
                # その自明な1/Nを超えた点を「初期感染者を超える最初のP」とする。
                n_value = float(q.N.iloc[0])
                positive = q[q.meanRinf > 1.0 / n_value + 1e-12].sort_values("P")
                first_positive = float(positive.P.iloc[0]) if not positive.empty else math.nan
                rows.append({"networkType": network, "phi": phi, "model": label,
                             "mu1": mu1, "mu2": 1.0 if label == "SIR" else 2.0 - mu1,
                             "firstBeyondSeedP": first_positive,
                             "Pc_Rinf_0.01": pc_crossing(q, 0.01),
                             "Pc_Rinf_0.05": pc_crossing(q, 0.05)})
pc = pd.DataFrame(rows)
args.output.parent.mkdir(parents=True, exist_ok=True)
csv_out = args.output.with_name("onset_pc_values.csv")
pc.to_csv(csv_out, index=False)

def title(ax, text, size=15):
    ax.set_title(text, fontproperties=font, fontsize=size)

with PdfPages(args.output) as pdf:
    fig = plt.figure(figsize=(8.3, 11.7)); fig.patch.set_facecolor("white")
    fig.text(.08, .93, "observerありシミュレーションの数値立ち上がりPc", fontproperties=font, fontsize=20)
    fig.text(.08, .86, "N=100,000、各条件1,000回、ER・RR・BA、Φ=0.05/0.10/0.30", fontproperties=font, fontsize=11)
    fig.text(.08, .76, "このPDFでのPc", fontproperties=font, fontsize=14, weight="bold")
    fig.text(.08, .70, "有限サイズ・有限回の計算では、厳密な転移点を直接観測できない。そこで2種類を併記する。",
             fontproperties=font, fontsize=11)
    fig.text(.10, .62, "1. 初期感染者を超える最初のP：平均R∞が1/Nを超えた最初の点（刻み幅0.05）", fontproperties=font, fontsize=10)
    fig.text(.10, .56, "2. Pc(R∞=0.01)：平均R∞=0.01を横切るPを隣接点間で線形補間した値", fontproperties=font, fontsize=10)
    fig.text(.08, .43, "本研究では2を主な数値Pcとして扱う。P=0でも初期感染者1人は回復するため、", fontproperties=font, fontsize=11)
    fig.text(.08, .39, "単にR∞>0とするだけでは全条件でP=0になる。初期1人を超える指標は補助的に示す。", fontproperties=font, fontsize=11)
    fig.text(.08, .24, "SPIR条件：μ=(μ₁+μ₂)/2=1。比較したμ₁は0.25, 0.5, 0.75, 1.0, 1.5。", fontproperties=font, fontsize=11)
    fig.text(.08, .18, "PはSIR/SPIRで1辺あたり感染確率を一致させた横軸である。", fontproperties=font, fontsize=11)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    for phi in phis:
        fig, ax = plt.subplots(figsize=(11.7, 8.3))
        sub = pc[pc.phi.sub(phi).abs() < 1e-9].copy()
        show = sub[["networkType", "model", "mu1", "mu2", "firstBeyondSeedP", "Pc_Rinf_0.01", "Pc_Rinf_0.05"]]
        cell = []
        for _, r in show.iterrows():
            model = "SIR" if r["model"] == "SIR" else f"SPIR μ₁={r['mu1']:g}, μ₂={r['mu2']:g}"
            fmt = lambda x: "-" if pd.isna(x) else f"{x:.3f}"
            cell.append([r["networkType"], model, fmt(r["firstBeyondSeedP"]),
                         fmt(r["Pc_Rinf_0.01"]), fmt(r["Pc_Rinf_0.05"])])
        table = ax.table(cellText=cell, colLabels=["network", "model", "初期1人を超えるP", "Pc: R∞=0.01", "Pc: R∞=0.05"],
                         loc="center", cellLoc="center", colLoc="center", colWidths=[.12,.33,.17,.17,.17])
        table.auto_set_font_size(False); table.set_fontsize(9); table.scale(1, 1.55)
        for (r, c), cell_obj in table.get_celld().items():
            cell_obj.set_text_props(fontproperties=font)
            if r == 0: cell_obj.set_facecolor("#d9e8f5")
        title(ax, f"Φ={phi:g} の数値Pc")
        ax.axis("off"); pdf.savefig(fig, bbox_inches="tight"); plt.close(fig)

    fig, axes = plt.subplots(1, len(networks), figsize=(5*len(networks), 4), sharey=True, constrained_layout=True)
    if len(networks) == 1: axes = [axes]
    for ax, network in zip(axes, networks):
        q = d[(d.networkType == network) & (d.model == "SPIR")]
        for phi in phis:
            vals = pc[(pc.networkType == network) & (pc.phi.sub(phi).abs() < 1e-9) & (pc.model == "SPIR")]
            ax.plot(vals["mu1"], vals["Pc_Rinf_0.01"], "o-", label=f"Φ={phi:g}")
        ax.set_xlabel("μ₁", fontproperties=font); ax.set_title(network, fontproperties=font)
        ax.grid(ls=":", alpha=.4)
        ax.xaxis.label.set_fontproperties(font); ax.yaxis.label.set_fontproperties(font)
    axes[0].set_ylabel("Pc（R∞=0.01の補間値）", fontproperties=font)
    axes[0].legend(prop=font, frameon=False)
    fig.suptitle("μ₁を変えたときの数値Pc", fontproperties=font)
    pdf.savefig(fig); plt.close(fig)

print(args.output.resolve())
print(csv_out.resolve())
