#!/usr/bin/env python3
"""ER起点でC≈0.129に停滞した結果とRR起点でC=.5へ到達した結果を比較する。"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"copy/clustering_012_explanation"
ER=pd.read_csv(ROOT/"copy/requested_variant/data/c_vs_lcc.csv")
RR=pd.read_csv(ROOT/"copy/requested_variant/data/rr_c_vs_lcc_final.csv")
FONT=FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")

def jp(ax):
    for x in [ax.xaxis.label,ax.yaxis.label,ax.title]: x.set_fontproperties(FONT)
    ax.grid(ls=":",alpha=.4)

OUT.mkdir(parents=True,exist_ok=True)
rr=RR.groupby("targetC",as_index=False).agg(actualC=("actualC","mean"),lcc=("lccFraction","mean"))
fig,axes=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True)
axes[0].plot(ER.targetC,ER.actualC,"o-",label="ER起点（N=100,000）")
axes[0].plot(rr.targetC,rr.actualC,"s-",label="RR次数4（N=10,000）")
axes[0].plot([0,.5],[0,.5],"--",color="#777",label="target=actual")
axes[0].axhline(ER.actualC.max(),color="#d1495b",ls=":",
                label=f"ER最大 {ER.actualC.max():.3f}")
axes[0].set(xlabel="目標クラスタリング係数",ylabel="実際に到達したC",
            title="ER起点だけがC≈0.129で停滞")
axes[1].plot(ER.actualC,ER.lccFraction,"o-",label="ER起点")
axes[1].plot(rr.actualC,rr.lcc,"s-",label="RR次数4")
axes[1].set(xlabel="実際のクラスタリング係数 C",ylabel="巨大連結成分割合",
            title="保存された結果のLCC")
for ax in axes: jp(ax);ax.legend(prop=FONT,frameon=False)
fig.suptitle("C≈0.12停滞の再確認：次数保存・単調増加edge swap",
             fontproperties=FONT,fontsize=16)
fig.savefig(OUT/"er_limit_vs_rr_comparison.png",dpi=240)
