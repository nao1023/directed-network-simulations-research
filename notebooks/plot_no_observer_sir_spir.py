#!/usr/bin/env python3
"""observerなしのSIR/SPIRをlambdaに対して比較する。"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"copy/no_observer_sir_spir"
summary=pd.read_csv(OUT/"lambda_sweep_summary.csv")
raw=pd.read_csv(OUT/"raw_results.csv")
raw=raw[(raw.experiment.eq("lambda")) & np.isclose(raw.phi,0)]
prob=(raw.assign(major=raw.finalRecoveredFraction.ge(.01))
      .groupby(["networkType","model","lambda"],as_index=False).major.mean())
prob.to_csv(OUT/"major_outbreak_probability.csv",index=False)

font=FontProperties(fname="/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
colors={"SIR":"#1565c0","SPIR":"#d1495b"}
fig,axes=plt.subplots(2,3,figsize=(13,7),sharex="col",sharey="row",constrained_layout=True)
for col,network in enumerate(["ER","BA","CLUSTERED"]):
    for model in ["SIR","SPIR"]:
        q=summary[(summary.networkType.eq(network)) & (summary.model.eq(model))].sort_values("lambda")
        axes[0,col].plot(q["lambda"],q.meanFinalRecoveredFraction,color=colors[model],label=model)
        axes[0,col].fill_between(q["lambda"],q.ci95Lower,q.ci95Upper,color=colors[model],alpha=.15)
        p=prob[(prob.networkType.eq(network)) & (prob.model.eq(model))].sort_values("lambda")
        axes[1,col].plot(p["lambda"],p.major,color=colors[model],label=model)
    axes[0,col].set_title(network)
    axes[1,col].set_xlabel("感染率 λ")
    for row in range(2):
        axes[row,col].grid(ls=":",alpha=.4)
        for obj in [axes[row,col].xaxis.label,axes[row,col].yaxis.label,axes[row,col].title]:
            obj.set_fontproperties(font)
axes[0,0].set_ylabel("平均最終感染割合 R∞")
axes[1,0].set_ylabel("大流行確率 P(R∞≥0.01)")
axes[0,0].legend(prop=font,frameon=False)
fig.suptitle("ObserverなしのSIRとSPIR比較（N=10,000、300 runs/条件）",
             fontproperties=font,fontsize=16)
fig.savefig(OUT/"no_observer_sir_spir_comparison.png",dpi=240)

# Same data against per-edge transmissibility.  This separates the fact that
# equal lambda and equal mean duration do not imply equal transmission chance.
fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,constrained_layout=True)
for ax,network in zip(axes,["ER","BA","CLUSTERED"]):
    for model in ["SIR","SPIR"]:
        q=summary[(summary.networkType.eq(network)) & (summary.model.eq(model))].sort_values("lambda").copy()
        lam=q["lambda"].to_numpy()
        transmissibility=lam/(lam+1) if model=="SIR" else 1-(2/(2+lam))**2
        ax.plot(transmissibility,q.meanFinalRecoveredFraction,color=colors[model],label=model)
    ax.set(xlabel="1辺あたり伝達率 T",title=network);ax.grid(ls=":",alpha=.4)
    for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(font)
axes[0].set_ylabel("平均最終感染割合 R∞");axes[0].yaxis.label.set_fontproperties(font)
axes[0].legend(prop=font,frameon=False)
fig.suptitle("同じ結果を伝達率Tで比較",fontproperties=font,fontsize=16)
fig.savefig(OUT/"no_observer_sir_spir_by_transmissibility.png",dpi=240)
