#!/usr/bin/env python3
"""共通の1辺感染確率PでSIR/SPIRのRinfを比較する。"""
from pathlib import Path
import argparse
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument("--input", type=Path,
                    default=ROOT/"copy/psir_pspir_comparison/results.csv")
parser.add_argument("--output-dir", type=Path)
args=parser.parse_args()
input_path=args.input.resolve()
OUT=(args.output_dir.resolve() if args.output_dir else input_path.parent)
OUT.mkdir(parents=True, exist_ok=True)
d=pd.read_csv(input_path)
n=int(d.N.iloc[0])
runs=int(d.runs.iloc[0])
font=FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
colors={"SIR":"#1565c0","SPIR":"#d1495b"}

def style(ax):
    for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(font)
    ax.grid(ls=":",alpha=.4)

fig,axes=plt.subplots(2,3,figsize=(13,7),sharex="col",sharey="row",constrained_layout=True)
for col,network in enumerate(["ER","RR","BA"]):
    for model in ["SIR","SPIR"]:
        q=d[(d.networkType.eq(network)) & (d.model.eq(model))].sort_values("P")
        axes[0,col].plot(q.P,q.meanRinf,color=colors[model],marker="o",ms=3,label=model)
        axes[0,col].fill_between(q.P,q.ci95Lower,q.ci95Upper,color=colors[model],alpha=.14)
        axes[1,col].plot(q.P,q.majorOutbreakProbability,color=colors[model],marker="o",ms=3,label=model)
    axes[0,col].set_title(network);axes[1,col].set_xlabel("1辺あたり感染確率 P")
    for row in range(2):style(axes[row,col])
axes[0,0].set_ylabel("平均最終感染割合 R∞")
axes[1,0].set_ylabel("大流行確率 P(R∞≥0.01)")
axes[0,0].legend(prop=font,frameon=False)
fig.suptitle(f"同じ感染力PでのSIRとSPIR比較（N={n:,}、{runs:,} runs/条件）",
             fontproperties=font,fontsize=16)
fig.savefig(OUT/"psir_pspir_rinf_comparison.png",dpi=240)

fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,constrained_layout=True)
rows=[]
for ax,network in zip(axes,["ER","RR","BA"]):
    sir=d[(d.networkType.eq(network)) & d.model.eq("SIR")].set_index("P")
    spir=d[(d.networkType.eq(network)) & d.model.eq("SPIR")].set_index("P")
    delta=spir.meanRinf-sir.meanRinf
    ax.axhline(0,color="#777",ls="--")
    ax.plot(delta.index,delta,"o-",color="#7b1fa2")
    ax.set(xlabel="1辺あたり感染確率 P",title=network);style(ax)
    for probability,value in delta.items():rows.append((network,probability,value))
axes[0].set_ylabel("平均R∞の差（SPIR − SIR）")
axes[0].yaxis.label.set_fontproperties(font)
fig.suptitle("感染力Pを揃えた後に残るモデル差",fontproperties=font,fontsize=16)
fig.savefig(OUT/"psir_pspir_difference.png",dpi=240)
pd.DataFrame(rows,columns=["networkType","P","deltaMeanRinf"]).to_csv(OUT/"difference.csv",index=False)
