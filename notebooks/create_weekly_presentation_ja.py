#!/usr/bin/env python3
"""Observer modelの週次研究発表用PDFと追加図を生成する。"""
from __future__ import annotations

from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
COPY=ROOT/"copy"
WEEK=COPY/"weekly_presentation"
FIG=WEEK/"figures"
OUT=WEEK/"weekly_research_presentation_ja.pdf"

def jpfont():
    for p in [Path("/System/Library/Fonts/Supplemental/Arial Unicode.ttf"),
              Path("/System/Library/Fonts/Hiragino Sans GB.ttc")]:
        if p.exists(): return FontProperties(fname=str(p))
    raise FileNotFoundError("Japanese font not found")
FONT=jpfont()

def wrap(s,width=42):
    return "\n".join(sum((["\n"] if not p else textwrap.wrap(p,width=width,
        break_long_words=True,break_on_hyphens=False) for p in s.split("\n")),[])).replace("\n\n\n","\n\n")

def base(title, number, subtitle=None):
    fig=plt.figure(figsize=(13.333,7.5),facecolor="white")
    fig.text(.045,.935,title,fontproperties=FONT,fontsize=25,weight="bold",va="top")
    if subtitle: fig.text(.047,.875,subtitle,fontproperties=FONT,fontsize=12,color="#555",va="top")
    fig.text(.965,.025,str(number),fontproperties=FONT,fontsize=9,color="#777",ha="right")
    return fig

def bullets(fig,items,x=.07,y=.80,size=16,width=48,gap=.12):
    for item in items:
        txt=wrap(item,width)
        fig.text(x,y,"● "+txt,fontproperties=FONT,fontsize=size,va="top",linespacing=1.45)
        y-=gap+.027*(txt.count("\n"))

def save(pdf,fig): pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

def make_figures(th,rr,full_rr,fig3,alpha_data,matched_data,fixed_raw,matched_raw):
    FIG.mkdir(parents=True,exist_ok=True)
    # Quick threshold verification
    z=th.meanDegree.iloc[0]; theory=th.mu.iloc[0]/(z-1)
    peak=th.loc[th.meanFiniteOutbreakCount.idxmax()]
    fig,ax=plt.subplots(figsize=(7.4,4.8),constrained_layout=True)
    ax.plot(th["lambda"],th.meanFiniteOutbreakCount,"o-",ms=4,label="有限流行の平均感染者数")
    ax.axvline(theory,color="black",ls="--",label=f"理論値 {theory:.3f}")
    ax.axvline(peak["lambda"],color="#d1495b",ls=":",label=f"今回のピーク {peak['lambda']:.2f}")
    ax.set(xlabel="感染率 λ",ylabel="平均感染者数",title="短時間の独立検証：ER転移点")
    for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    ax.legend(prop=FONT,frameon=False);ax.grid(ls=":",alpha=.4)
    fig.savefig(FIG/"quick_threshold_check.png",dpi=240);plt.close(fig)

    # Quick RR versus full RR
    def agg(d): return d.groupby("targetC",as_index=False).agg(C=("actualC","mean"),U=("meanObserverResidualLcc","mean"))
    q,f=agg(rr),agg(full_rr)
    fig,ax=plt.subplots(figsize=(7.4,4.8),constrained_layout=True)
    ax.plot(f.C,f.U,"o-",label="本計算 N=10,000, 5 networks")
    ax.plot(q.C,q.U,"s--",label="独立確認 N=5,000, 3 networks")
    ax.set(xlabel="クラスタリング係数 C",ylabel="observer後の残存LCC U",
           title="RR：別サイズ・別seedでも傾向が再現")
    for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    ax.legend(prop=FONT,frameon=False);ax.grid(ls=":",alpha=.4)
    fig.savefig(FIG/"rr_robustness_check.png",dpi=240);plt.close(fig)

    # Observer effect size from Fig3
    g=fig3.groupby(["targetC","treatment","lambda"],as_index=False).mean(numeric_only=True)
    fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True,constrained_layout=True)
    for ax,c in zip(axes,[0,.5]):
        d=g[g.targetC.eq(c)]
        none=d[d.treatment.eq("NONE")].set_index("lambda").meanRinf
        obs=d[d.treatment.eq("OBSERVER")].set_index("lambda").meanRinf
        common=none.index.intersection(obs.index)
        ax.plot(common,(none.loc[common]-obs.loc[common]),"o-",color="#ef6c00")
        ax.set_title(f"C={c:g}");ax.set_xlabel("感染率 λ");ax.grid(ls=":",alpha=.4)
    axes[0].set_ylabel("observerによる R∞ の減少量")
    for ax in axes:
        for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    fig.suptitle("Observer介入の効果量（処置なし − observer）",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"observer_effect_size.png",dpi=240);plt.close(fig)

    # Preliminary SPIR alpha sensitivity with 95% CI from 200 runs.
    networks=["ER","BA","CLUSTERED"]
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,constrained_layout=True)
    for ax,network in zip(axes,networks):
        d=alpha_data[alpha_data.networkType.eq(network)]
        for phi,marker in [(.1,"o"),(.3,"s")]:
            q=d[np.isclose(d.phi,phi)].sort_values("alpha")
            ax.errorbar(q.alpha,q.meanFinalRecoveredFraction,
                        yerr=[q.meanFinalRecoveredFraction-q.ci95Lower,
                              q.ci95Upper-q.meanFinalRecoveredFraction],
                        marker=marker,capsize=2,label=f"φ={phi:g}")
        ax.set_xscale("log");ax.set_title(network);ax.set_xlabel("発症率 α");ax.grid(ls=":",alpha=.4)
        for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    axes[0].set_ylabel("最終感染割合 R∞");axes[0].yaxis.label.set_fontproperties(FONT)
    axes[0].legend(prop=FONT,frameon=False)
    fig.suptitle("予備SPIR計算：平均総感染時間を1に固定",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"spir_alpha_preliminary.png",dpi=240);plt.close(fig)

    # Matching only the mean duration changes edge transmissibility.
    alphas=np.linspace(1.01,20,500); mu_i=alphas/(alphas-1) # sirMu=1
    transmissibility=1-(alphas/(alphas+1))*(mu_i/(mu_i+1))
    fig,ax=plt.subplots(figsize=(7.4,4.8),constrained_layout=True)
    ax.plot(alphas,transmissibility,label="SPIR（平均総感染時間=1）")
    ax.axhline(.5,color="black",ls="--",label="SIR：T=1/2")
    ax.axvline(2,color="#d1495b",ls=":",label="α=2：T=5/9")
    ax.set(xlabel="発症率 α",ylabel="1辺あたり伝達率 T",title="平均感染時間を揃えてもTは一致しない")
    for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    ax.grid(ls=":",alpha=.4);ax.legend(prop=FONT,frameon=False)
    fig.savefig(FIG/"spir_transmissibility.png",dpi=240);plt.close(fig)

    # Compare the original fixed-lambda sweep with a sweep that matches both
    # mean infectious duration and total per-edge transmissibility to SIR.
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,constrained_layout=True)
    for ax,network in zip(axes,networks):
        fixed=alpha_data[alpha_data.networkType.eq(network)]
        matched=matched_data[matched_data.networkType.eq(network)]
        for phi,color in [(.1,"#1565c0"),(.3,"#d1495b")]:
            a=fixed[np.isclose(fixed.phi,phi)].sort_values("alpha")
            b=matched[np.isclose(matched.phi,phi)].sort_values("alpha")
            ax.plot(a.alpha,a.meanFinalRecoveredFraction,"o-",color=color,
                    alpha=.65,label=f"φ={phi:g}, λ固定")
            ax.plot(b.alpha,b.meanFinalRecoveredFraction,"s--",color=color,
                    label=f"φ={phi:g}, T固定")
        ax.set_xscale("log");ax.set_title(network);ax.set_xlabel("発症率 α");ax.grid(ls=":",alpha=.4)
        for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    axes[0].set_ylabel("最終感染割合 R∞");axes[0].yaxis.label.set_fontproperties(FONT)
    axes[2].legend(prop=FONT,frameon=False,fontsize=8)
    fig.suptitle("α比較の設計を改善：平均時間固定に加えてTも固定",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"spir_alpha_design_comparison.png",dpi=240);plt.close(fig)

    # Decompose the unconditional mean into major-outbreak probability and
    # conditional size.  The 1% cutoff is explicitly exploratory, not a phase
    # transition estimator.
    fixed=fixed_raw[(fixed_raw.experiment.eq("alpha")) & np.isclose(fixed_raw.phi,.1)].copy()
    matched=matched_raw[(matched_raw.experiment.eq("alpha_matched_T")) & np.isclose(matched_raw.phi,.1)].copy()
    fixed["design"]="λ固定"; matched["design"]="T固定"
    runs=pd.concat([fixed,matched],ignore_index=True)
    runs["major"]=runs.finalRecoveredFraction.ge(.01)
    rows=[]
    for keys,d in runs.groupby(["networkType","design","alpha"]):
        major=d[d.major]
        rows.append((*keys,d.major.mean(),major.finalRecoveredFraction.mean() if len(major) else np.nan))
    dec=pd.DataFrame(rows,columns=["networkType","design","alpha","probability","conditionalSize"])
    dec.to_csv(WEEK/"data"/"spir_alpha_outbreak_decomposition.csv",index=False)
    fig,axes=plt.subplots(2,3,figsize=(12,7),sharex="col",sharey="row",constrained_layout=True)
    for col,network in enumerate(networks):
        for design,style,marker in [("λ固定","-","o"),("T固定","--","s")]:
            d=dec[(dec.networkType.eq(network)) & (dec.design.eq(design))].sort_values("alpha")
            axes[0,col].plot(d.alpha,d.probability,style,marker=marker,label=design)
            axes[1,col].plot(d.alpha,d.conditionalSize,style,marker=marker,label=design)
        axes[0,col].set_title(network);axes[1,col].set_xlabel("発症率 α")
        axes[0,col].set_xscale("log");axes[1,col].set_xscale("log")
        for row in range(2): axes[row,col].grid(ls=":",alpha=.4)
    axes[0,0].set_ylabel("大流行確率  P(R∞≥0.01)")
    axes[1,0].set_ylabel("大流行時の平均 R∞")
    axes[0,2].legend(prop=FONT,frameon=False)
    for ax in axes.flat:
        for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]:obj.set_fontproperties(FONT)
    fig.suptitle("平均R∞を分解（φ=0.1、探索的な1%閾値）",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"spir_alpha_outbreak_decomposition.png",dpi=240);plt.close(fig)
    return theory,float(peak["lambda"])

def main():
    th=pd.read_csv(WEEK/"data"/"threshold_quick.csv")
    rr=pd.read_csv(WEEK/"data"/"rr_clustering_quick.csv")
    full_rr=pd.read_csv(COPY/"requested_variant"/"data"/"rr_c_vs_lcc_final.csv")
    fig3=pd.read_csv(COPY/"paper_exact"/"data"/"figure3_summary.csv")
    alpha_data=pd.read_csv(WEEK/"spir_exploration"/"alpha_sweep_summary.csv")
    matched_data=pd.read_csv(WEEK/"spir_matched_T"/"alpha_sweep_summary.csv")
    fixed_raw=pd.read_csv(WEEK/"spir_exploration"/"raw_results.csv")
    matched_raw=pd.read_csv(WEEK/"spir_matched_T"/"raw_results.csv")
    theory,quick_peak=make_figures(th,rr,full_rr,fig3,alpha_data,matched_data,fixed_raw,matched_raw)
    with PdfPages(OUT) as pdf:
        fig=base("Observer nodeによる感染抑制：再現・検証・拡張",1,
                 "Takaguchi, Hasegawa, Yoshida (2014) の再現からSPIR・配置最適化まで")
        fig.text(.07,.70,"本発表の内容",fontproperties=FONT,fontsize=22,color="#174a7e",weight="bold")
        bullets(fig,["連続時間SIRの理論転移点と実装を照合",
                     "高口論文Fig.2・Fig.3の公開条件を再現",
                     "RRとERでクラスタリング係数Cを操作し、LCCとUを比較",
                     "別N・別seedの短時間計算で主要傾向を再確認",
                     "論文化に必要な新規性と追加検証を整理"],y=.62,size=17,gap=.09)
        save(pdf,fig)

        fig=base("研究の目的：なぜこの問題を見るのか",2)
        bullets(fig,["Observerは感染者を検知すると、他の感受性隣人を即時に免疫化する。少数の監視ノードで大流行を抑えられる可能性がある。",
                     "ネットワークの次数分布と三角形構造が、observerの効果をどのように変えるかを明らかにしたい。",
                     "再現計算は実装の妥当性確認であり、その後に『潜伏感染を検知できないSPIR』へ拡張するための基盤になる。"],y=.80,size=18,gap=.15)
        fig.text(.08,.24,"中心的な問い",fontproperties=FONT,fontsize=20,color="#174a7e",weight="bold")
        fig.text(.10,.17,"同じobserver割合でも、ネットワーク構造と検知可能性によって\n感染抑制効果はどこまで変わるか？",
                 fontproperties=FONT,fontsize=20,weight="bold",linespacing=1.5)
        save(pdf,fig)

        fig=base("モデルと検証方針",3)
        bullets(fig,["感染：SI辺1本あたり率 λ、回復：感染者1人あたり率 μ。Gillespie法でSI辺を一様選択する。",
                     "Observer：自身は感染せず、隣人jの感染直後に作動し、j以外の感受性隣人を免疫化する。",
                     "妥当性確認①：observerなしで既知の転移点から立ち上がるか。",
                     "妥当性確認②：observerありで高口論文と曲線順序・転移位置・C依存性が一致するか。",
                     "構造評価：元ネットワークのLCCと、observerのegocentric networkを除いた残存LCC Uを測る。"],y=.81,size=16,gap=.105)
        fig.text(.68,.16,r"$T=\frac{\lambda}{\lambda+\mu},\quad"
                 r"T_c\frac{\langle k^2\rangle-\langle k\rangle}{\langle k\rangle}=1$",
                 fontsize=20,ha="center")
        save(pdf,fig)

        fig=base("結果1：理論転移点から立ち上がるか",4,
                 "今日の短時間再計算：ER, N=20,000, 300 runs/λ, 別seed")
        ax=fig.add_axes([.08,.18,.56,.62]);ax.imshow(plt.imread(FIG/"quick_threshold_check.png"));ax.axis("off")
        fig.text(.68,.74,"事前予想",fontproperties=FONT,fontsize=18,color="#174a7e",weight="bold")
        fig.text(.68,.68,"ER・平均次数4・μ=1では\nλc=1/(4−1)=0.333...",
                 fontproperties=FONT,fontsize=16,linespacing=1.5)
        fig.text(.68,.50,"結果",fontproperties=FONT,fontsize=18,color="#174a7e",weight="bold")
        fig.text(.68,.44,f"有限流行規模のピーク：λ≈{quick_peak:.2f}\n理論値：λ≈{theory:.3f}",
                 fontproperties=FONT,fontsize=16,linespacing=1.5)
        fig.text(.68,.27,"解釈",fontproperties=FONT,fontsize=18,color="#174a7e",weight="bold")
        fig.text(.68,.21,"粗い刻み・300反復の短時間計算でも\n理論値近傍にピーク。実装は整合的。",
                 fontproperties=FONT,fontsize=14,linespacing=1.5)
        save(pdf,fig)

        fig=base("結果2：高口論文Fig.3の統計的再現",5,
                 "N=10,000, degree-4 RR, φ=0.1, μ=1, 10 networks × 1000 seeds")
        ax=fig.add_axes([.05,.18,.60,.66]);ax.imshow(plt.imread(COPY/"paper_exact"/"figures"/"figure3_reproduced.png"));ax.axis("off")
        bullets(fig,["C≈0：理論転移点λc=0.5付近から立ち上がる。",
                     "処置なし ＞ random vaccination ＞ observer の順にR∞が小さい。",
                     "C=0.5ではobserver曲線の抑制が特に強い。",
                     "公開条件と定性的傾向は一致。ただし未公開seedのため完全一致とは主張しない。"],x=.68,y=.76,size=14,gap=.12,width=28)
        save(pdf,fig)

        fig=base("結果3：Observer効果量はCでどう変わるか",6)
        ax=fig.add_axes([.06,.17,.61,.68]);ax.imshow(plt.imread(FIG/"observer_effect_size.png"));ax.axis("off")
        bullets(fig,["測定量：処置なしのR∞ − observerありのR∞。大きいほど介入効果が強い。",
                     "事前予想：高Cではobserver周囲の三角形内の感染経路をまとめて遮断でき、効果量が増える。",
                     "結果：C=0.5側で広いλ範囲に大きな抑制効果。予想および元論文と整合。"],x=.70,y=.73,size=14,gap=.15,width=28)
        save(pdf,fig)

        fig=base("結果4：Cと巨大連結成分（RR）",7,
                 "本計算：N=10,000, 5 networks, 200 observer placements/network/C")
        ax=fig.add_axes([.05,.13,.61,.72]);ax.imshow(plt.imread(COPY/"requested_variant"/"figures"/"rr_c_vs_giant_component_final.png"));ax.axis("off")
        bullets(fig,["なぜLCC/Uか：感染率が十分大きいときの構造的な最大到達範囲を評価するため。",
                     "事前予想：次数保存なので元LCCはほぼ一定、observer後のUはCとともに低下。",
                     "結果：元LCCはC=0.3までほぼ1。一方Uは0.900から0.766へ低下。予想通り。",
                     "C=0.4以降は元LCCも少し低下するため、感染抑制の一部は分断の寄与。"],x=.69,y=.77,size=13.5,gap=.125,width=29)
        save(pdf,fig)

        fig=base("短時間の独立計算でも再現するか",8,
                 "別seed・N=5,000・3 networks × 100 placementsで再実行")
        ax=fig.add_axes([.08,.17,.58,.68]);ax.imshow(plt.imread(FIG/"rr_robustness_check.png"));ax.axis("off")
        bullets(fig,["本計算と短時間計算のU(C)はほぼ重なる。",
                     "Nとseedを変えても、高CほどUが減少する傾向は安定。",
                     "単一ネットワーク固有の偶然ではないことを簡易確認した。",
                     "ただし厳密な有限サイズ解析には、より多くのNとnetwork instanceが必要。"],x=.69,y=.75,size=14,gap=.13,width=29)
        save(pdf,fig)

        fig=base("予想と違った点・そこから分かったこと",9)
        bullets(fig,["ER由来の次数保存rewiringでは、目標C=0.3に対して実測C≈0.129で頭打ち。RRではC=0.5まで到達した。",
                     "理由：RRは全ノード次数4で三角形を均一に作りやすい。ERは次数が不均一で、単調増加するランダム2-edge swapが局所的な行き止まりへ入りやすい。",
                     "重要：C≈0.129はERの数学的上限ではなく、現在の探索アルゴリズムでの到達限界。",
                     "Cを増やすとobserver後Uだけでなく元LCCも高Cで低下した。介入効果と単純なネットワーク分断を分離して解釈する必要がある。"],y=.80,size=16,gap=.14)
        save(pdf,fig)

        fig=base("この研究は論文に発展できるか",10)
        fig.text(.06,.82,"結論：再現だけでは新規性が不足するが、SPIR拡張を軸にすれば可能性がある。",
                 fontproperties=FONT,fontsize=19,weight="bold",color="#9b2c2c")
        bullets(fig,["新規な問い：潜伏感染Pは感染を広げるがobserverには検知されない。検知不能期間が介入効果をどこまで失わせるか。",
                     "主要パラメータ：発症率α、observer割合φ、感染率λ、クラスタリングC、ネットワーク種類。",
                     "仮説：αが小さいほどP期間が長く、observer作動前の感染が増えるため、特に高Cで得られた利点が弱まる。",
                     "論文候補：SIRとSPIRの相図、臨界observer割合、C×αの交互作用、構造指標Uが検知遅延下でも予測力を持つか。"],y=.70,size=15.5,gap=.13)
        save(pdf,fig)

        fig=base("新規探索：SPIRでαを変えると何が起きたか",11,
                 "N=10,000, 200 runs/condition, λ=1, 平均[P]+平均[I]=1")
        ax=fig.add_axes([.05,.16,.63,.70]);ax.imshow(plt.imread(FIG/"spir_alpha_preliminary.png"));ax.axis("off")
        bullets(fig,["Pも感染性を持つが、observerはPを検知できない。P→Iの時点で初めて作動。",
                     "単純予想：αが小さくP期間が長いほど、検知前感染が増えてR∞が単調増加。",
                     "実結果：多くの条件でα≈1.5～2付近に山。単純予想と異なった。",
                     "C=0.3・φ=0.3ではほぼ全αで小規模。強い介入下ではα差が見えにくい。"],x=.70,y=.76,size=13.5,gap=.13,width=29)
        save(pdf,fig)

        fig=base("非単調性の理由：平均時間だけでは公平でない",12)
        ax=fig.add_axes([.06,.16,.57,.69]);ax.imshow(plt.imread(FIG/"spir_transmissibility.png"));ax.axis("off")
        fig.text(.67,.78,r"$T_{SPIR}=1-\frac{\alpha}{\alpha+\lambda}"
                 r"\frac{\mu_I}{\mu_I+\lambda}$",fontsize=20)
        bullets(fig,["平均総感染時間を1に揃えても、感染期間分布の分散が変わる。",
                     "λ=1、α=2、μI=2ではTSPIR=5/9。SIRのT=1/2より高い。",
                     "したがってR∞の山は『検知遅延』だけでなく『伝達率の変化』も含む。",
                     "改善：①平均時間固定、②T固定の2設計を分け、検知遅延の純効果を同定する。"],x=.67,y=.68,size=14,gap=.13,width=29)
        save(pdf,fig)

        fig=base("追加検証：伝達率Tまで揃えると山は不明瞭",13,
                 "N=10,000, 200 runs/condition；実線=λ固定、破線=T固定")
        ax=fig.add_axes([.05,.16,.64,.70]);ax.imshow(plt.imread(FIG/"spir_alpha_design_comparison.png"));ax.axis("off")
        bullets(fig,["T固定ではαごとにλを解析的に調整し、SIRと同じT=1/2にした。平均総感染時間も1のまま。",
                     "λ固定で見えたα≈1.5～2の山は、T固定後には明瞭な共通傾向ではない。",
                     "各点の95%CIは広く重なる。現時点でαの単調効果を主張できない。",
                     "重要な発見：前の山を検知遅延だけの効果と解釈すると誤る。反復増加と条件付き解析が必要。"],x=.71,y=.76,size=13.2,gap=.14,width=27)
        save(pdf,fig)

        fig=base("なぜ平均値の誤差が大きいのか",14,
                 "平均R∞ = 大流行確率 × 大流行時規模（小流行の寄与を除けば）")
        ax=fig.add_axes([.05,.12,.66,.73]);ax.imshow(plt.imread(FIG/"spir_alpha_outbreak_decomposition.png"));ax.axis("off")
        bullets(fig,["1人のseedから始めるため、早期消滅と大流行が混在し、R∞の分布は二峰的になる。",
                     "そこで探索的にR∞≥1%を『大流行』とし、発生確率と条件付き規模へ分解した。",
                     "αによる揺れの一部は、大流行規模より『大流行になるか』の標本誤差に由来する。",
                     "1%は便宜的な閾値。論文化では閾値感度と有限サイズスケーリングを行う。"],x=.73,y=.76,size=13.0,gap=.14,width=26)
        save(pdf,fig)

        fig=base("限界と次の一手",15)
        bullets(fig,["現段階は検証・探索段階。ER高C領域、SPIRの理論、実データでの頑健性は未完了。",
                     "次の優先課題①：平均感染時間固定と伝達率T固定を別々に行い、αの効果を分解。",
                     "次の優先課題②：同一基礎ネットワーク上でCだけを変え、複数network instanceの95%CIを示す。",
                     "次の優先課題③：R∞だけでなく、発症前感染割合、observer作動率、検知前二次感染数を測る。",
                     "次の優先課題④：有限サイズスケーリングで転移点を推定し、単なる曲線の見た目に依存しない。"],y=.80,size=16,gap=.13)
        fig.text(.07,.12,"発表時に言うべきこと：一致した点と未解決点を分け、完全再現・理論上限など未確認の主張はしない。",
                 fontproperties=FONT,fontsize=15,weight="bold",color="#174a7e")
        save(pdf,fig)

        fig=base("第1部まとめ：再現からSPIR拡張へ",16)
        bullets(fig,["理論転移点、Gillespie実装、observerルールを独立に検証した。",
                     "高口論文の主要傾向を公開条件の範囲で統計的に再現した。",
                     "RRではC=0.5まで生成でき、高Cほどobserver残存LCC Uが低下した。",
                     "別N・別seedの短時間計算でも同じ傾向を確認した。",
                     "SPIRでは平均時間とTを分けて統制し、初期の非単調性を安易に解釈できないことを確認。"],y=.78,size=19,gap=.13)
        fig.text(.5,.12,"次の研究質問：『症状が出る前に感染が広がると、observer戦略はいつ破綻するか？』",
                 fontproperties=FONT,fontsize=20,weight="bold",ha="center",color="#9b2c2c")
        save(pdf,fig)
    print(OUT)

if __name__=="__main__": main()
