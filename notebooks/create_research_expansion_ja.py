#!/usr/bin/env python3
"""保存済みシミュレーションを再解析し、研究展開用の日本語別冊を作る。"""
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
OUTDIR=WEEK/"research_expansion"
FIG=OUTDIR/"figures"
DATA=OUTDIR/"data"
OUT=OUTDIR/"research_expansion_ideas_ja.pdf"
def jpfont():
    for path in [Path("/System/Library/Fonts/Supplemental/Arial Unicode.ttf"),
                 Path("/System/Library/Fonts/Hiragino Sans GB.ttc")]:
        if path.exists(): return FontProperties(fname=str(path))
    raise FileNotFoundError("Japanese font not found")
FONT=jpfont()
plt.rcParams["axes.unicode_minus"]=False

def style(ax):
    for obj in [ax.xaxis.label,ax.yaxis.label,ax.title]: obj.set_fontproperties(FONT)
    ax.grid(ls=":",alpha=.35)

def base(title,page,subtitle=None):
    fig=plt.figure(figsize=(12.8,7.2),facecolor="white")
    fig.text(.045,.94,title,fontproperties=FONT,fontsize=25,weight="bold",va="top")
    if subtitle: fig.text(.047,.875,subtitle,fontproperties=FONT,fontsize=12,color="#555",va="top")
    # 統合版では第1部16枚に続くため、通し番号17〜29を表示する。
    fig.text(.965,.025,str(page+16),fontproperties=FONT,fontsize=9,color="#777",ha="right")
    return fig

def wrap(s,n=40): return "\n".join(textwrap.wrap(s,n))
def bullets(fig,items,x=.07,y=.80,size=16,gap=.13,width=44):
    for item in items:
        t=wrap(item,width)
        fig.text(x,y,"● "+t,fontproperties=FONT,fontsize=size,va="top",linespacing=1.4)
        y-=gap+.027*t.count("\n")

def make_analysis():
    FIG.mkdir(parents=True,exist_ok=True);DATA.mkdir(parents=True,exist_ok=True)
    intervention=pd.read_csv(COPY/"paper_exact/data/figure2a_summary.csv")
    degree=pd.read_csv(COPY/"paper_exact/data/figure2c_degree.csv")
    raw=pd.read_csv(WEEK/"spir_matched_T/raw_results.csv")
    placement=pd.read_csv(DATA/"placement_comparison.csv")
    ba_robust=pd.read_csv(DATA/"ba_placement_robustness.csv")

    # Mechanism: aggregate independent network instances before plotting.
    obs=intervention[intervention.treatment.eq("OBSERVER")]
    mech=obs.groupby("phi",as_index=False).agg(
        Rinf=("meanRinf","mean"), activated=("meanActivatedObserverFraction","mean"),
        immunized=("meanImmunizedFraction","mean"), effective=("meanEffectiveVaccinatedFraction","mean"))
    mech.to_csv(DATA/"observer_mechanism_vs_phi.csv",index=False)
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    axes[0].plot(mech.phi,mech.Rinf,"o-",label="最終感染割合")
    axes[0].set(xlabel="observer割合 φ",ylabel="R∞",title="介入量と流行規模")
    axes[1].plot(mech.phi,mech.activated,"o-",label="作動observer")
    axes[1].plot(mech.phi,mech.immunized,"s-",label="追加免疫")
    axes[1].plot(mech.phi,mech.effective,"^-",label="作動+追加免疫")
    axes[1].set(xlabel="observer割合 φ",ylabel="全ノードに占める割合",title="observer介入の内部機構")
    for ax in axes: style(ax);ax.legend(prop=FONT,frameon=False)
    fig.savefig(FIG/"observer_mechanism.png",dpi=240);plt.close(fig)

    # Degree-resolved outcomes; suppress extremely sparse degree classes.
    d=degree[degree.nodeCount.ge(20)].copy()
    d.to_csv(DATA/"degree_risk_filtered.csv",index=False)
    fig,ax=plt.subplots(figsize=(7.5,4.6),constrained_layout=True)
    ax.plot(d.degree,d.recoveredFraction,"o-",label="感染・回復割合")
    ax.plot(d.degree,d.immunizedFraction,"s-",label="observerによる免疫割合")
    ax.set(xlabel="次数 k",ylabel="ノード割合",title="次数による感染リスクと介入到達の偏り")
    style(ax);ax.legend(prop=FONT,frameon=False)
    fig.savefig(FIG/"degree_resolved_outcomes.png",dpi=240);plt.close(fig)

    # Sensitivity to the operational definition of a major outbreak.
    a=raw[(raw.experiment.eq("alpha_matched_T")) & np.isclose(raw.phi,.1)].copy()
    thresholds=[.005,.01,.02,.05]; rows=[]
    for (network,alpha),g in a.groupby(["networkType","alpha"]):
        for threshold in thresholds:
            major=g.finalRecoveredFraction.ge(threshold)
            rows.append((network,alpha,threshold,major.mean(),
                         g.loc[major,"finalRecoveredFraction"].mean() if major.any() else np.nan))
    sensitivity=pd.DataFrame(rows,columns=["networkType","alpha","threshold","majorOutbreakProbability","conditionalMeanRinf"])
    sensitivity.to_csv(DATA/"major_outbreak_threshold_sensitivity.csv",index=False)
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,constrained_layout=True)
    for ax,network in zip(axes,["ER","BA","CLUSTERED"]):
        q=sensitivity[sensitivity.networkType.eq(network)]
        for threshold in thresholds:
            z=q[np.isclose(q.threshold,threshold)].sort_values("alpha")
            ax.plot(z.alpha,z.majorOutbreakProbability,marker="o",label=f"閾値 {100*threshold:g}%")
        ax.set_xscale("log");ax.set(xlabel="発症率 α",title=network);style(ax)
    axes[0].set_ylabel("大流行確率");axes[0].yaxis.label.set_fontproperties(FONT)
    axes[2].legend(prop=FONT,fontsize=8,frameon=False)
    fig.suptitle("大流行の定義を変えた感度分析（T固定、φ=0.1）",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"major_outbreak_threshold_sensitivity.png",dpi=240);plt.close(fig)

    # Strategy comparison.  The clustered graph is degree-4 regular, so the
    # high-degree strategy becomes a randomized tie and serves as a control.
    fig,axes=plt.subplots(2,3,figsize=(12,7),sharex="col",sharey="row",constrained_layout=True)
    for row,model in enumerate(["SIR","SPIR"]):
        for col,network in enumerate(["ER","BA","CLUSTERED"]):
            ax=axes[row,col]
            for strategy,linestyle,marker in [("RANDOM","-","o"),("HIGH_DEGREE","--","s")]:
                q=placement[(placement.model.eq(model)) & (placement.networkType.eq(network)) &
                            (placement.placement.eq(strategy))].sort_values("phi")
                ax.plot(q.phi,q.meanRinf,linestyle,marker=marker,label=strategy)
                ax.fill_between(q.phi,q.ci95Lower,q.ci95Upper,alpha=.12)
            ax.grid(ls=":",alpha=.4);ax.set_title(f"{network} / {model}")
            if row==1: ax.set_xlabel("observer割合 φ")
            if col==0: ax.set_ylabel("最終感染割合 R∞")
            style_fn=[ax.xaxis.label,ax.yaxis.label,ax.title]
            for obj in style_fn: obj.set_fontproperties(FONT)
    axes[0,2].legend(prop=FONT,frameon=False,fontsize=8)
    fig.suptitle("Observer配置戦略：random対high-degree（300 runs/condition）",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"placement_strategy_comparison.png",dpi=240);plt.close(fig)

    # Structural explanation: observer share of nodes versus share of edge ends.
    structural=placement[placement.model.eq("SIR")].copy()
    structural.to_csv(DATA/"placement_structural_coverage.csv",index=False)
    fig,axes=plt.subplots(2,3,figsize=(12,7),sharex="col",constrained_layout=True)
    for col,network in enumerate(["ER","BA","CLUSTERED"]):
        q=structural[structural.networkType.eq(network)]
        for strategy,linestyle,marker in [("RANDOM","-","o"),("HIGH_DEGREE","--","s")]:
            z=q[q.placement.eq(strategy)].sort_values("phi")
            axes[0,col].plot(z.phi,z.observerStubFraction,linestyle,marker=marker,label=strategy)
            axes[1,col].plot(z.observerStubFraction,z.meanRinf,linestyle,marker=marker,label=strategy)
        axes[0,col].plot([0,.16],[0,.16],":",color="#777",label="node割合=辺端割合")
        axes[0,col].set_title(network);axes[0,col].set_ylabel("observerが占める辺端割合")
        axes[1,col].set_xlabel("observerが占める辺端割合");axes[1,col].set_ylabel("SIRのR∞")
        for row in range(2):
            axes[row,col].grid(ls=":",alpha=.35)
            for obj in [axes[row,col].xaxis.label,axes[row,col].yaxis.label,axes[row,col].title]:
                obj.set_fontproperties(FONT)
    axes[0,2].legend(prop=FONT,fontsize=8,frameon=False)
    fig.suptitle("高次数配置が効く構造的理由：少数nodeで多数の辺端を覆う",fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"placement_edge_coverage.png",dpi=240);plt.close(fig)

    # Grid-based operational target, deliberately not interpolated between phi values.
    target_rows=[]
    for keys,g in placement.groupby(["networkType","model","placement"]):
        reached=g[g.meanRinf.lt(.05)]
        target_rows.append((*keys,reached.phi.min() if len(reached) else np.nan))
    pd.DataFrame(target_rows,columns=["networkType","model","placement","minimumTestedPhiForMeanRinfBelow0.05"]).to_csv(
        DATA/"placement_target_phi.csv",index=False)

    aggregate=ba_robust.groupby(["model","placement"],as_index=False).agg(
        networkInstances=("networkInstance","nunique"),meanRinfAcrossNetworks=("meanRinf","mean"),
        sdAcrossNetworks=("meanRinf","std"),meanStubFraction=("observerStubFraction","mean"))
    aggregate.to_csv(DATA/"ba_placement_robustness_aggregate.csv",index=False)
    baseline=ba_robust[ba_robust.placement.eq("NONE")][["networkInstance","model","meanRinf"]].rename(
        columns={"meanRinf":"baselineRinf"})
    efficiency=ba_robust[~ba_robust.placement.eq("NONE")].merge(
        baseline,on=["networkInstance","model"])
    efficiency["preventedFraction"]=efficiency.baselineRinf-efficiency.meanRinf
    efficiency["preventedPerObserver"]=efficiency.preventedFraction/.02
    efficiency.to_csv(DATA/"ba_placement_efficiency.csv",index=False)
    fig,axes=plt.subplots(1,3,figsize=(11,4),constrained_layout=True)
    colors={"SIR":"#1565c0","SPIR":"#d1495b"}
    for model in ["SIR","SPIR"]:
        q=ba_robust[ba_robust.model.eq(model)]
        wide=q.pivot(index="networkInstance",columns="placement",values="meanRinf")
        for instance,row in wide.iterrows():
            axes[0].plot([0,1,2],[row.RANDOM,row.ACQUAINTANCE,row.HIGH_DEGREE],
                         "o-",color=colors[model],alpha=.45)
        high=q[q.placement.eq("HIGH_DEGREE")]
        axes[1].scatter(high.observerStubFraction,high.meanRinf,label=model,color=colors[model])
    axes[0].set_xticks([0,1,2],["random","acquaintance","high-degree"],fontproperties=FONT)
    axes[0].set(ylabel="各networkの平均R∞",title="10個すべてで低下")
    for placement,marker in [("RANDOM","o"),("ACQUAINTANCE","^"),("HIGH_DEGREE","s")]:
        q=ba_robust[ba_robust.placement.eq(placement)]
        axes[2].scatter(q.meanObserverDegree,q.meanRinf,marker=marker,label=placement,alpha=.75)
    axes[1].set(xlabel="上位2%が占める辺端割合",ylabel="平均R∞",title="辺カバーと結果")
    axes[2].set(xlabel="observerの平均次数",ylabel="平均R∞",title="選ばれたnodeの違い")
    for ax in axes:
        style(ax)
        handles,labels=ax.get_legend_handles_labels()
        if handles: ax.legend(prop=FONT,fontsize=8,frameon=False)
    fig.suptitle("BA配置効果の独立network追試（N=10,000、10 networks、200 runs/condition）",
                 fontproperties=FONT,fontsize=14)
    fig.savefig(FIG/"ba_placement_robustness.png",dpi=240);plt.close(fig)

    fig,axes=plt.subplots(1,2,figsize=(9,4.5),sharey=True,constrained_layout=True)
    order=["RANDOM","ACQUAINTANCE","HIGH_DEGREE"]
    for ax,model in zip(axes,["SIR","SPIR"]):
        groups=[efficiency[(efficiency.model.eq(model)) & (efficiency.placement.eq(p))].preventedPerObserver
                for p in order]
        bp=ax.boxplot(groups,tick_labels=["random","acquaintance","high-degree"],patch_artist=True)
        for box,color in zip(bp["boxes"],["#90caf9","#ffcc80","#ef9a9a"]): box.set_facecolor(color)
        ax.set_title(model);ax.set_ylabel("observer 1人あたり感染減少人数")
        style(ax)
        for label in ax.get_xticklabels(): label.set_fontproperties(FONT)
    fig.suptitle("同じ2%のobserverでも配置により介入効率が変わる（BA、10 networks）",
                 fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"ba_placement_efficiency.png",dpi=240);plt.close(fig)

    info_rows=[]
    q_map={"NOISY_25":.25,"NOISY_50":.50,"NOISY_75":.75,"HIGH_DEGREE":1.0}
    for model in ["SIR","SPIR"]:
        for placement,qvalue in q_map.items():
            z=ba_robust[(ba_robust.model.eq(model)) & (ba_robust.placement.eq(placement))]
            info_rows.append((model,qvalue,z.meanRinf.mean(),z.meanRinf.std(),
                              z.observerStubFraction.mean(),z.meanObserverDegree.mean()))
    information=pd.DataFrame(info_rows,columns=["model","observationProbability","meanRinfAcrossNetworks",
        "sdAcrossNetworks","meanStubFraction","meanObserverDegree"])
    information.to_csv(DATA/"degree_information_curve.csv",index=False)
    fig,axes=plt.subplots(1,2,figsize=(9,4.5),constrained_layout=True)
    for model,color,marker in [("SIR","#1565c0","o"),("SPIR","#d1495b","s")]:
        z=information[information.model.eq(model)].sort_values("observationProbability")
        axes[0].errorbar(z.observationProbability,z.meanRinfAcrossNetworks,yerr=z.sdAcrossNetworks,
                         marker=marker,capsize=3,color=color,label=model)
        axes[1].plot(z.observationProbability,z.meanStubFraction,marker=marker,color=color,label=model)
    axes[0].set(xlabel="各接触を観測する確率 q",ylabel="network間平均 R∞",title="不完全次数情報でも感染抑制")
    axes[1].set(xlabel="各接触を観測する確率 q",ylabel="上位2%が占める辺端割合",title="粗い情報でもハブを同定")
    for ax in axes: style(ax);ax.legend(prop=FONT,frameon=False)
    fig.suptitle("次数情報の価値：25%観測から完全観測まで（BA、10 networks）",
                 fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"degree_information_value.png",dpi=240);plt.close(fig)

    # Scenario analysis: c is an R-infinity-equivalent cost of full observation.
    decision=[]
    for model in ["SIR","SPIR"]:
        z=information[information.model.eq(model)].sort_values("observationProbability")
        for cost in np.linspace(0,.10,201):
            objective=z.meanRinfAcrossNetworks.to_numpy()+cost*z.observationProbability.to_numpy()
            best=int(np.argmin(objective))
            decision.append((model,cost,z.observationProbability.iloc[best],objective[best]))
    decision=pd.DataFrame(decision,columns=["model","fullObservationCost","optimalObservationProbability","minimumObjective"])
    decision.to_csv(DATA/"degree_information_cost_scenarios.csv",index=False)
    fig,axes=plt.subplots(1,2,figsize=(9,4.5),constrained_layout=True)
    for model,color in [("SIR","#1565c0"),("SPIR","#d1495b")]:
        z=decision[decision.model.eq(model)]
        axes[0].step(z.fullObservationCost,z.optimalObservationProbability,where="post",label=model,color=color)
        axes[1].plot(z.fullObservationCost,z.minimumObjective,label=model,color=color)
    axes[0].set(xlabel="完全接触調査の費用 c",ylabel="選択される観測確率 q",title="費用に応じた調査精度")
    axes[1].set(xlabel="完全接触調査の費用 c",ylabel="min [ R∞ + c q ]",title="最小化後の総損失")
    for ax in axes: style(ax);ax.legend(prop=FONT,frameon=False)
    fig.suptitle("仮想費用によるシナリオ最適化（候補q=0.25, 0.5, 0.75, 1）",
                 fontproperties=FONT,fontsize=15)
    fig.savefig(FIG/"degree_information_cost_scenario.png",dpi=240);plt.close(fig)

def make_pdf():
    with PdfPages(OUT) as pdf:
        fig=base("第2部：配置・情報・費用対効果へ",1,
                 "新規シミュレーションを大量に回さず、保存済みデータを別の問いで再解析")
        bullets(fig,["介入機構：observerは何人作動し、何人を追加免疫化したか。",
                     "不均一性：次数の高いノードほど感染・免疫化されやすいか。",
                     "頑健性：『大流行』の定義を0.5〜5%へ変えても解釈は保たれるか。",
                     "研究展開：検知遅延、配置戦略、費用、ネットワーク構造を独立した研究軸にする。"],y=.76,size=19,gap=.14)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果1：observerの人数と実際の介入量は違う",2,
                 "高口モデル再現データ、BA、10 network instances、1000 runs/condition")
        ax=fig.add_axes([.05,.16,.65,.68]);ax.imshow(plt.imread(FIG/"observer_mechanism.png"));ax.axis("off")
        bullets(fig,["φは配置したobserverの割合だが、全observerが流行を検知するとは限らない。",
                     "作動率と追加免疫率を測ると、なぜR∞が下がったかを機構として説明できる。",
                     "発展案：1件検知・1人免疫化あたりの費用を設定し、最小費用のφを求める。"],x=.73,y=.74,size=14,gap=.15,width=28)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果2：次数別に見ると平均値では消える差が見える",3,
                 "nodeCount<20の不安定な次数階級は図から除外")
        ax=fig.add_axes([.07,.17,.58,.67]);ax.imshow(plt.imread(FIG/"degree_resolved_outcomes.png"));ax.axis("off")
        bullets(fig,["高次数ノードは接触辺が多く、感染機会とobserver介入を受ける機会の両方が増える。",
                     "平均R∞だけでは、介入がハブを守ったのか周辺ノードを守ったのか分からない。",
                     "発展案：random配置とhigh-degree配置を、同じ人数・同じ費用で比較する。"],x=.69,y=.74,size=14,gap=.15,width=30)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果3：大流行閾値の感度分析",4,
                 "SPIR、平均感染時間とTを固定、φ=0.1、200 runs/condition")
        ax=fig.add_axes([.05,.17,.65,.66]);ax.imshow(plt.imread(FIG/"major_outbreak_threshold_sensitivity.png"));ax.axis("off")
        bullets(fig,["ER・BAでは0.5〜5%の閾値で曲線の大枠は近く、早期消滅との分離は比較的安定。",
                     "clustered networkでは流行規模が小さく、閾値選択の影響が大きい。",
                     "結論：固定1%だけで断定せず、閾値感度を併記する必要がある。"],x=.73,y=.74,size=14,gap=.16,width=28)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果4：高次数配置は特にBAで強い",5,
                 "N=10,000、300 runs/condition；SPIRは平均感染時間とTをSIRに一致")
        ax=fig.add_axes([.05,.12,.66,.73]);ax.imshow(plt.imread(FIG/"placement_strategy_comparison.png"));ax.axis("off")
        bullets(fig,["BAではφ=0.02でもhigh-degree配置がR∞を大幅に低下させた。ハブ監視の効果と整合する。",
                     "ERでもhigh-degree配置がrandom配置より有利だが、BAほど極端ではない。",
                     "次数4固定のclustered networkでは全ノードが同順位。2配置の差が小さいことが負の対照になる。",
                     "注意：network instanceは各種類1つ。配置seedも異なるため、複数networkでの追試が必要。"],x=.73,y=.77,size=12.8,gap=.135,width=27)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果5：ハブ監視は少数で多くの辺を覆う",6,
                 "辺端割合＝observerの次数和 / 全ノードの次数和")
        ax=fig.add_axes([.05,.12,.66,.73]);ax.imshow(plt.imread(FIG/"placement_edge_coverage.png"));ax.axis("off")
        bullets(fig,["random配置では、node割合φとobserverが占める辺端割合がおおむね一致する。",
                     "BAのhigh-degree配置は少数nodeで多数の辺端を覆い、感染経路の中心を監視できる。",
                     "degree-4 networkでは全nodeの次数が同じなので、辺端割合は必ずφ。戦略差も生じにくい。",
                     "これは相関であり因果分解ではないが、配置効果を説明する構造指標候補になる。"],x=.73,y=.77,size=12.8,gap=.135,width=27)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果6：局所情報だけでも配置を改善できる",7,
                 "φ=0.02、各network・各条件200反復、別master seed")
        ax=fig.add_axes([.05,.16,.65,.67]);ax.imshow(plt.imread(FIG/"ba_placement_robustness.png"));ax.axis("off")
        bullets(fig,["知人をobserverにするacquaintance配置は、全体の次数順位を必要としない。",
                     "SIRのnetwork間平均R∞：random 0.406、acquaintance 0.195、high-degree 0.0156。",
                     "辺端カバー率も約2.0%、6.9%、16.8%となり、感染抑制と同じ順序だった。",
                     "情報コストをrandom < acquaintance < high-degreeとみなし、費用対効果を比較できる。"],x=.73,y=.76,size=13,gap=.14,width=27)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果7：1人あたりの感染減少効果を比較",8,
                 "効率=(observerなしのR∞ − 配置後のR∞) / φ、φ=0.02")
        ax=fig.add_axes([.08,.17,.56,.65]);ax.imshow(plt.imread(FIG/"ba_placement_efficiency.png"));ax.axis("off")
        bullets(fig,["observerなしを同じ10ネットワークで追加計算し、絶対的な感染減少量を算出した。",
                     "同じ人数でもhigh-degree配置の1人あたり効果が最大、acquaintanceが中間になった。",
                     "費用を加えると、全体情報取得の追加費用と感染減少便益の損益分岐を計算できる。",
                     "注意：ここでの『人数』は割合の比から換算した平均値。医療経済的な金銭費用ではない。"],x=.68,y=.76,size=13.5,gap=.14,width=31)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果8：25%の接触観測でも主要ハブを捉えられる",9,
                 "各nodeの接触を確率qで独立に観測し、推定次数上位2%をobserver化")
        ax=fig.add_axes([.07,.17,.58,.65]);ax.imshow(plt.imread(FIG/"degree_information_value.png"));ax.axis("off")
        bullets(fig,["q=0.25でも辺端の約15.6%を覆い、完全情報の約16.8%に近かった。",
                     "SIRのR∞はq=0.25で0.0224、完全情報で0.0159。SPIRでも同様の傾向。",
                     "BAではハブが突出しているため、接触の欠測が多くても上位nodeを識別しやすい。",
                     "発展：観測費用cqと感染損失を合わせ、最適な調査精度qを決める。"],x=.68,y=.76,size=13.5,gap=.14,width=31)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("結果9：調査精度を意思決定問題に変換",10,
                 "仮想目的関数 J(q)=R∞(q)+cq；cは完全観測費用のR∞換算値")
        ax=fig.add_axes([.07,.17,.58,.65]);ax.imshow(plt.imread(FIG/"degree_information_cost_scenario.png"));ax.axis("off")
        bullets(fig,["c=0なら感染だけを最小化するため、完全観測q=1が選ばれる。",
                     "cが増えると、追加情報の小さな改善より調査費用が上回り、粗いqが選ばれる。",
                     "目的は具体的な政策推奨ではなく、感染モデルを資源配分問題へ接続すること。",
                     "実用化には検査・調査費用と感染1件の損失を実データで推定する必要がある。"],x=.68,y=.76,size=13.3,gap=.14,width=31)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("関連させて膨らませられる6つの研究軸",11)
        bullets(fig,["配置戦略：random / high-degree / community境界。仮説はBAでhigh-degree配置が少数observerでも有利。",
                     "不完全検知：検知確率qと遅延τを導入。現実の検査感度・報告遅れに対応する。",
                     "費用最適化：observer、検査、免疫化に別々の費用を置き、R∞制約下の最小費用を探す。",
                     "公平性：介入効果と負担を次数・community別に測り、一部集団への集中を評価する。",
                     "適応行動：検知後に辺を一時削除する。免疫化ではなく接触削減としてモデル化する。",
                     "頑健性：平均次数、次数分布、C、assortativityを変え、どの構造指標が成否を予測するか調べる。"],y=.82,size=15.5,gap=.105,width=72)
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("短期・中期・論文化の優先順位",12)
        bullets(fig,["短期：observer作動率・追加免疫率・大流行確率を全図で併記。既存コードとデータで実施可能。",
                     "予備完了：random配置対high-degree配置。次は複数network instanceで95%CIを評価。",
                     "次：SPIRで検知確率q×発症率αの二次元相図を作り、observer戦略の破綻境界を定義。",
                     "中期：C×α×φを絞った設計で複数network instanceを用い、階層的に不確実性を評価。",
                     "論文化の核：『ネットワーク構造が発症前感染下のobserver surveillanceの費用対効果をどう変えるか』。"],y=.80,size=17,gap=.13,width=68)
        fig.text(.07,.10,"注意：追加図は探索的解析。因果的・普遍的結論ではなく、次の検証仮説を作るために使う。",
                 fontproperties=FONT,fontsize=15,weight="bold",color="#9b2c2c")
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

        fig=base("全体まとめ：再現から意思決定研究へ",13)
        bullets(fig,["基礎検証：理論転移点、Gillespie過程、observer即時介入を独立に確認した。",
                     "構造効果：クラスタリングと残存LCCを測り、observer介入が感染可能構造をどう変えるか示した。",
                     "病態拡張：検知不能なPを含むSPIRでは、平均感染期間だけでなく伝達率Tの統制が必要と判明した。",
                     "配置効果：BAではhigh-degree配置が10ネットワーク全てで強く、acquaintance配置もrandomより有効だった。",
                     "情報価値：接触の25%観測でも主要ハブを捉え、調査精度を費用最適化問題へ接続できた。"],y=.80,size=16.5,gap=.125,width=70)
        fig.text(.5,.10,"中心的な研究課題：限られた情報と予算の下で、発症前感染を抑えるobserverをどこに置くべきか",
                 fontproperties=FONT,fontsize=18,weight="bold",ha="center",color="#9b2c2c")
        pdf.savefig(fig,bbox_inches="tight");plt.close(fig)

def main():
    make_analysis();make_pdf();print(OUT)

if __name__=="__main__": main()
