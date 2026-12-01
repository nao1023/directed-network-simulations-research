"""Explain high-replication SIR>SPIR evidence, controls, and the limits of simulation proof."""
from pathlib import Path
from datetime import datetime
import json,hashlib,subprocess
import numpy as np
import pandas as pd
from fractions import Fraction
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/sir_greater_spir_verification_20261103'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    verify=json.loads((OUT/'analysis_verification.json').read_text())
    summary=pd.read_csv(OUT/'summary.csv');graphs=pd.read_csv(OUT/'summary_by_graph.csv')
    delta=pd.read_csv(OUT/'paired_differences.csv');dg=pd.read_csv(OUT/'paired_differences_by_graph.csv')
    primary=pd.read_csv(OUT/'primary_confirmatory_results.csv');audit=pd.read_csv(OUT/'network_audit.csv')
    validation=pd.read_csv(OUT/'validation.csv');exact=pd.read_csv(OUT/'exact_search.csv')
    large_check=pd.read_csv(OUT/'large_crosscheck_summary.csv')
    large_verify=json.loads((OUT/'large_crosscheck_verification.json').read_text())
    assert large_verify['all_four_cases_agree'] and large_verify['initial_ids_matched']
    assert sha(OUT/'large_algorithm_crosscheck.csv')==large_verify['raw_sha256']
    mechanism=pd.read_csv(OUT/'mechanism_summary.csv')
    mechanism_verify=json.loads((OUT/'mechanism_verification.json').read_text())
    assert mechanism_verify['diagnostic_runs']==64000 and mechanism_verify['original_model_unchanged']
    for name,h in mechanism_verify['raw_sha256'].items():assert sha(OUT/'mechanism_points'/name)==h
    star_proof=json.loads((OUT/'star_rational_proof.json').read_text())
    star_checks=pd.read_csv(OUT/'star_checks.csv')
    assert len(star_checks)==4
    for z in star_proof['results']:
        assert Fraction(z['exactSIR'])-Fraction(z['exactSPIR'])==Fraction(z['exactDifference'])>0
    small=star_checks[star_checks.N==9]
    assert ((small.fullStateMean-small.analyticMean).abs()<1e-10).all()
    assert ((star_checks.sampleMean-star_checks.analyticMean).abs()<=6*star_checks.SE+.001).all()
    star_hash={}
    for n,m in [(9,7),(20,13)]:
        streams=[]
        for mode in ['SIR_I','SPIR_P']:
            file=OUT/f'star_N{n}_{mode}_samples.csv';a=pd.read_csv(file)
            assert len(a)==100000 and a.initialNode.between(0,m).all() and a.recovered.between(1,n).all()
            streams.append(a[['run','randomSeed','initialNode']]);star_hash[file.name]=sha(file)
        assert streams[0].equals(streams[1])
    def get(n,p,k,mode='SIR_I',on=True):
        a=summary[(summary.N==n)&np.isclose(summary.P,p)&(summary.initial==k)&(summary['mode']==mode)&(summary.intervention==on)]
        assert len(a)==1,(n,p,k,mode,on);return a.iloc[0]
    def effect(n,p,k,mode='SPIR_P',on=True):
        a=delta[(delta.N==n)&np.isclose(delta.P,p)&(delta.initial==k)&(delta['mode']==mode)&(delta.intervention==on)]
        assert len(a)==1;return a.iloc[0]
    font=FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family':font.get_name(),'font.size':10,'pdf.fonttype':42,'axes.unicode_minus':False})
    path=OUT/'SIR_greater_than_SPIR_verification_ja.pdf';index=[]
    modes=[('SIR_I','SIR：初期I','black'),('SPIR_P','SPIR：初期P','#d55e00'),('SPIR_I','SPIR：初期I','#0072b2')]
    def page(title,text,rows=1,cols=2):
        fig=plt.figure(figsize=(12,8.5));fig.text(.06,.95,title,fontsize=18)
        fig.text(.06,.83,text,fontsize=11,linespacing=1.5)
        axes=fig.subplots(rows,cols,squeeze=False,gridspec_kw=dict(left=.09,right=.95,bottom=.12,top=.73,wspace=.30,hspace=.48))
        return fig,axes
    def save(pdf,fig,title):
        index.append(dict(page=len(index)+1,title=title))
        footer='有限星形の存在証明。ER4の主検証とは別のネットワーク。' if '星形' in title else '主検証：ER平均次数4・モデル1・8独立graph。対照や診断の条件は各ページに記載。'
        fig.text(.06,.035,f'{footer}  {len(index)}',fontsize=8.5)
        pdf.savefig(fig)
        if len(index) in [1,4,5,6]:fig.savefig(OUT/f'preview_{len(index):02d}.png',dpi=100)
        plt.close(fig)
    def graphcurve(ax,nodes,p,seedfun,metric,on=True):
        for mode,label,color in modes:
            vals=[get(n,p,seedfun(n),mode,on) for n in nodes]
            y=[v[metric] for v in vals];ax.plot(nodes,y,'o-',color=color,label=label)
            if metric=='meanFraction':ax.fill_between(nodes,np.array(y)-[v.graphMean99Half for v in vals],np.array(y)+[v.graphMean99Half for v in vals],color=color,alpha=.1)
            if metric=='prob1':ax.fill_between(nodes,[v.lower1 for v in vals],[v.upper1 for v in vals],color=color,alpha=.1)
        ax.set_xscale('log');ax.set_xticks(nodes);ax.set_xticklabels(['1万','10万','30万']);ax.set_xlabel('ノード数N');ax.grid(alpha=.2)
    with PdfPages(path) as pdf:
        fig,axes=page('SIRのほうが広がる結果は、新しい大規模計算でも再現したか',
            '主検証：N=100,000、初期100人、φ=0.3、モデル1、λ比・μ比とも1:1。同じ1辺感染確率Pで比較。\n'
            '各モデル8,000試行（8個の独立ネットワーク×1,000回）。誤差棒はgraph平均に基づく近似99％区間。')
        for ax,p in zip(axes.flat,[.4,.5]):
            vals=[get(100000,p,100,m) for m in ['SIR_I','SPIR_P']]
            ax.bar(['SIR','SPIR'],[v.meanR for v in vals],yerr=[v.graphMean99Half*100000 for v in vals],capsize=5,color=['#555555','#d55e00'])
            for i,v in enumerate(vals):ax.text(i,v.meanR*1.03,f'{v.meanR:,.2f}人',ha='center',fontsize=13)
            e=effect(100000,p,100);ax.set_title(f'P={p:.2f}：8/8 graphでSIRが上' if e.positiveGraphs==8 else f'P={p:.2f}：正の差{int(e.positiveGraphs)}/8 graph')
            ax.set_ylabel('最終感染人数の平均');ax.set_ylim(0,max(v.meanR for v in vals)*1.25)
        fig.text(.06,.075,'確認するのは、この定義・条件での再現性。すべての条件の大小関係や、無限サイズの定理を証明したものではない。',fontsize=10)
        save(pdf,fig,'主検証の結論')

        fig=plt.figure(figsize=(12,8.5));fig.text(.06,.94,'結果を見る前に固定した計画とモデル',fontsize=20)
        text=(
            '対象はER・平均次数目標4、observerは一様に30％、モデル1（全隣人隔離）。\n'
            '隣の新しいIを認識すると、自身と引き金のI以外の全隣人を隔離。自分の発症では全隣人が対象。\n'
            'Pは認識できない。隔離されたP/Iも回復まで進む。隔離・回復後もobserverの監視は継続。\n\n'
            'SIR：μ=1、λ=P/(1−P)。初期はI。\n'
            'SPIR：μ₁=μ₂=1、λ₁=λ₂=1/√(1−P)−1。通常比較の初期はP。\n'
            '初期状態の感度を見るため、初期だけIにしたSPIRも追加（その後の感染はPになる）。\n'
            '全初期感染者を配置してから、初期Iに対する認識を実行する。observerは初期感染者にしない。\n\n'
            '主検証：10万ノード、初期100人、P=.4/.5。新しい8graphで各1,000試行。\n'
            'サイズ：1万・10万・30万。初期1人／全体の0.1％／一部で100人固定を区別。\n'
            '対照：P=.7の交差後、observerなし、SPIRの初期I、初期人数の変更。\n'
            '主計算363,200試行。独立検証の720,000+480,000試行は主計算と混ぜない。\n\n'
            '予想に反する結果もすべて保存。元の図で選んだ条件を、新しいgraphと乱数で再検証した。\n'
            '初期ノードと乱数seedをモデル間でそろえ、各試行の人数差を計算。\n'
            'ネットワークと配置の変動を含む不確かさは、独立な8graphの平均差から評価する。\n'
            '99％区間は自由度7のt近似、保守的な係数3.5。少数graphによる近似という限界は残る。'
        )
        fig.text(.06,.15,text,fontsize=12,linespacing=1.6);save(pdf,fig,'事前計画とモデル規則')

        fig,axes=page('ネットワークとコードの独立検証',
            '24graphすべての単純性・実測平均次数・最大連結成分を感染計算前に確認。\n'
            '新実装は5ノードの独立CTMCと36条件で照合し、元の棄却法とも24条件で照合した。',2,2)
        for ax,col,title in [(axes[0,0],'meanDegree','実測平均次数'),(axes[0,1],'giantFraction','最大連結成分の割合')]:
            for n in [10000,100000,300000]:
                a=audit[audit.N==n];ax.plot(a.graph,a[col],'o-',label=f'N={n:,}')
            ax.set_xlabel('graph番号');ax.set_title(title);ax.legend(fontsize=8);ax.grid(alpha=.2)
        for ax,col,se,title in [(axes[1,0],'weightedMean','weightedSE','新しい重み付きGillespie − 厳密期待値'),(axes[1,1],'thinningMean','thinningSE','従来の棄却法 − 厳密期待値')]:
            z=validation[validation[col].notna()];ax.errorbar(np.arange(len(z)),z[col]-z.exactMean,yerr=1.96*z[se],fmt='.',capsize=2)
            ax.axhline(0,color='black');ax.set_title(title);ax.set_ylabel('最終感染人数の差');ax.set_xlabel('検証条件番号')
        save(pdf,fig,'ネットワークと独立実装の検証')

        fig,axes=page('10万ノードでも、従来の計算方式と一致するか',
            '主計算後の追加照合：graph0、初期100人。新方式と従来の棄却法を、各条件2,000組の同じ初期ノードで計算。\n'
            '計16,000回の追加計算は主検証363,200試行に含めない。初期ノードは全組一致し、平均差は試行誤差の範囲だった。')
        for ax,p in zip(axes.flat,[.4,.5]):
            z=large_check[large_check.P==p].set_index('mode').loc[['SIR_I','SPIR_P']]
            xx=np.arange(2);ax.bar(xx-.16,z.weightedMean,width=.32,color='#777777',label='新しい重み付き法')
            ax.bar(xx+.16,z.thinningMean,width=.32,color='#e69f00',label='従来の棄却法')
            ax.set_xticks(xx);ax.set_xticklabels(['SIR','SPIR']);ax.set_title(f'P={p:.2f}');ax.set_ylabel('最終感染人数の平均');ax.legend(fontsize=9)
        save(pdf,fig,'本計算サイズでの別方式照合')

        fig,axes=page('8個のネットワークそれぞれでSIRが上回ったか',
            '横軸はSIR−SPIRの最終感染割合の差（百分率ポイント）。右側ほどSIRが多い。\n'
            '各graphで同じ初期ノードを使った1,000試行の差を測定。誤差棒は固定graph内の試行差の95％区間。')
        for ax,p in zip(axes.flat,[.4,.5]):
            a=dg[(dg.N==100000)&(dg.P==p)&(dg.initial==100)&dg.intervention&(dg['mode']=='SPIR_P')].sort_values('graph')
            ax.errorbar(a.difference*100,a.graph,xerr=1.96*a.pairedSE*100,fmt='o',capsize=4,color='#d55e00')
            ax.axvline(0,color='black',ls='--');ax.set_yticks(range(8));ax.set_ylabel('graph番号');ax.set_xlabel('SIR − SPIR（百分率ポイント）');ax.set_title(f'P={p:.2f}');ax.grid(alpha=.2)
        save(pdf,fig,'graph別の主検証')

        nodes=[10000,100000,300000]
        fig,axes=page('初期感染割合0.1％を保ち、ノード数を増やす',
            '初期人数は1万で10人、10万で100人、30万で300人。上段は平均の最終感染割合、下段はSIR−SPIR。\n'
            '上段の帯・下段の誤差棒は8graphに基づく近似99％区間。初期IのSPIRは感度分析として別表示。',2,2)
        for col,p in enumerate([.4,.5]):
            graphcurve(axes[0,col],nodes,p,lambda n:round(.001*n),'meanFraction')
            for mode,label,color in modes[1:]:
                vals=[effect(n,p,round(.001*n),mode) for n in nodes]
                axes[1,col].errorbar(nodes,[v.difference*100 for v in vals],yerr=[[100*(v.difference-v.lower99) for v in vals],[100*(v.upper99-v.difference) for v in vals]],fmt='o-',capsize=3,color=color,label=f'SIR − {label}')
            axes[1,col].axhline(0,color='black',ls='--');axes[1,col].set_xscale('log');axes[1,col].set_xticks(nodes);axes[1,col].set_xticklabels(['1万','10万','30万']);axes[1,col].set_xlabel('ノード数N');axes[1,col].grid(alpha=.2)
            axes[0,col].set_title(f'P={p:.2f}');axes[0,col].set_ylabel('平均R∞');axes[1,col].set_ylabel('差（百分率ポイント）');axes[0,col].legend(fontsize=8);axes[1,col].legend(fontsize=8)
        save(pdf,fig,'初期密度固定でのサイズ変化')

        fig,axes=page('初期1人：広がる頻度と、広がった場合の人数を分ける',
            '上段は最終1％以上に達する確率（帯は固定8graph上のWilson95％区間）。\n'
            '下段は最終1％以上に達した試行だけの平均感染割合。平均全体の差を、その2つに分けて見る。',2,2)
        for col,p in enumerate([.4,.5]):
            graphcurve(axes[0,col],nodes,p,lambda n:1,'prob1');graphcurve(axes[1,col],nodes,p,lambda n:1,'conditionalMean1')
            axes[0,col].set_title(f'P={p:.2f}');axes[0,col].set_ylabel('最終1％以上に達する確率');axes[1,col].set_ylabel('達した場合の平均R∞')
            axes[0,col].legend(fontsize=8);axes[1,col].legend(fontsize=8)
        save(pdf,fig,'初期1人の確率と条件付き規模')

        fig,axes=page('初期人数の置き方で、逆転の見え方は変わるか',
            'P=.4で、初期1人・100人固定・0.1％固定を比較。10万ノードでは100人固定と0.1％固定は同じデータ。\n'
            '同じデータを別の独立試行として数えてはいない。右はSIR−SPIR（初期P）の差。')
        for seedfun,label,color in [(lambda n:1,'初期1人','#009e73'),(lambda n:100,'初期100人固定','#cc79a7'),(lambda n:round(.001*n),'初期0.1％固定','#d55e00')]:
            a=[get(n,.4,seedfun(n)) for n in nodes];b=[get(n,.4,seedfun(n),'SPIR_P') for n in nodes]
            axes[0,0].plot(nodes,[v.meanFraction for v in a],'o--',color=color,label='SIR '+label)
            axes[0,0].plot(nodes,[v.meanFraction for v in b],'s-',color=color,label='SPIR '+label)
            e=[effect(n,.4,seedfun(n)) for n in nodes];axes[0,1].errorbar(nodes,[v.difference*100 for v in e],yerr=[[100*(v.difference-v.lower99) for v in e],[100*(v.upper99-v.difference) for v in e]],fmt='o-',capsize=3,color=color,label=label)
        for ax in axes.flat:ax.set_xscale('log');ax.set_xticks(nodes);ax.set_xticklabels(['1万','10万','30万']);ax.set_xlabel('ノード数N');ax.grid(alpha=.2);ax.legend(fontsize=8)
        axes[0,0].set_ylabel('平均R∞');axes[0,1].set_ylabel('SIR − SPIR（百分率ポイント）');axes[0,1].axhline(0,color='black',ls='--');save(pdf,fig,'初期人数の感度分析')

        fig,axes=page('初期をIにそろえたSPIRも確認',
            'N=100,000、初期100人。SPIRの初期だけIに変更し、二次感染以降はPとする。\n'
            '注意：SPIRの初期IはP期の感染機会を失うため、初期の1辺感染確率までSIRと等しくなる比較ではない。')
        for ax,p in zip(axes.flat,[.4,.5]):
            vals=[get(100000,p,100,m) for m,_,_ in modes]
            ax.bar([label for _,label,_ in modes],[v.meanR for v in vals],yerr=[v.graphMean99Half*100000 for v in vals],capsize=4,color=[color for _,_,color in modes])
            ax.set_title(f'P={p:.2f}');ax.set_ylabel('最終感染人数の平均')
        save(pdf,fig,'初期Iをそろえた対照とその限界')

        fig,axes=page('observerなしの対照：同じPなら何がそろうか',
            'φ=0、N=10,000、初期1人、各graph200試行（計1,600）。隔離を完全に無効化。\n'
            '上段は最終1％以上に達する確率、下段は達した場合の平均感染割合。両段が同じになるとは仮定しない。',2,2)
        for col,p in enumerate([.4,.5]):
            vals=[get(10000,p,1,m,False) for m,_,_ in modes]
            axes[0,col].bar([label for _,label,_ in modes],[v.prob1 for v in vals],color=[c for _,_,c in modes]);axes[0,col].set_title(f'P={p:.2f}');axes[0,col].set_ylabel('最終1％以上に達する確率')
            axes[1,col].bar([label for _,label,_ in modes],[v.conditionalMean1 for v in vals],color=[c for _,_,c in modes]);axes[1,col].set_ylabel('達した場合の平均R∞')
        save(pdf,fig,'observerなしの確率と条件付き規模')

        fig,axes=page('平均だけの差ではないか：最終人数の分布',
            '主条件の8,000試行すべてを使用。横軸は最終感染割合、縦軸は「その値以下で終わる割合」。\n'
            '曲線が右側にあるほど、より多く感染する試行が多い。これは経験分布であり、数学的な確率順序の証明ではない。')
        for ax,p in zip(axes.flat,[.4,.5]):
            for mode,label,color in modes:
                subset=graphs[(graphs.N==100000)&(graphs.P==p)&(graphs.initial==100)&graphs.intervention&(graphs['mode']==mode)]
                values=np.concatenate([pd.read_csv(OUT/f'points/{i}.csv.gz',usecols=['recovered']).recovered.to_numpy()/100000 for i in subset.id]);values.sort()
                ax.plot(values,np.arange(1,len(values)+1)/len(values),color=color,label=label)
            ax.set_title(f'P={p:.2f}');ax.set_xlabel('最終感染割合');ax.set_ylabel('その値以下で終わる割合');ax.legend(fontsize=8);ax.grid(alpha=.2)
        save(pdf,fig,'最終感染割合の経験分布')

        fig,axes=page('大小関係は全条件で同じではない：対照と小グラフ',
            '左：P=.7、N=100,000、初期100人という、元の図でSPIRが上回る側の対照。\n'
            '右：6・7ノードの360条件を独立CTMCで計算。ここではSIRが上回る例は見つからなかった。')
        vals=[get(100000,.7,100,m) for m,_,_ in modes]
        axes[0,0].bar([l for _,l,_ in modes],[v.meanFraction for v in vals],color=[c for _,_,c in modes]);axes[0,0].set_ylabel('平均R∞');axes[0,0].set_title('交差後の対照：P=.7')
        axes[0,1].scatter(exact.SIRmean,exact.SPIRmean,s=9,alpha=.5);lo=min(exact.SIRmean.min(),exact.SPIRmean.min());hi=max(exact.SIRmean.max(),exact.SPIRmean.max())
        axes[0,1].plot([lo,hi],[lo,hi],'k--');axes[0,1].set_xlabel('SIRの厳密期待値');axes[0,1].set_ylabel('SPIRの厳密期待値');axes[0,1].set_title('上側がSPIRのほうが多い')
        save(pdf,fig,'逆方向の対照と小グラフでの未再現')

        fig,axes=page('機構の切り分け：observer自身の発症による隔離を変える',
            '追加の探索的診断：N=100,000、初期100人。隣のIの認識は保ち、自己発症時の規則だけを変える。\n'
            '元のモデル・主計算は変更しない。各診断条件も8graph×1,000試行、独立CTMC8条件で事前照合した。')
        for ax,p in zip(axes.flat,[.4,.5]):
            ss=get(100000,p,100)
            vals=[ss.meanR]+[mechanism[(mechanism.P==p)&(mechanism.initial==100)&(mechanism.rule==rule)].meanR.iloc[0] for rule in [0,1,2]]
            labels=['SIR','SPIR\n元の規則','SPIR\n自己発症で作動しない','SPIR\n隔離後の自己作動なし']
            ax.bar(labels,vals,color=['#555555','#d55e00','#009e73','#cc79a7'])
            ax.tick_params(axis='x',labelsize=8);ax.set_title(f'P={p:.2f}');ax.set_ylabel('最終感染人数の平均')
            for j,x in enumerate(vals):ax.text(j,x*1.025,f'{x:,.0f}',ha='center',fontsize=10)
            ax.set_ylim(0,max(vals)*1.2)
        save(pdf,fig,'自己発症規則を変えた機構診断')

        fig,axes=page('自己発症時の作動をなくすと、差の符号が変わったか',
            '横軸はSIR−SPIRの割合差。右ならSIRが多い、左ならSPIRが多い。初期100人、誤差棒は8graphの近似99％区間。\n'
            '自己発症で作動しない条件は、観測ルールそのものを変えた診断用モデル。元のモデルの修正ではない。')
        for ax,p in zip(axes.flat,[.4,.5]):
            a=mechanism[(mechanism.P==p)&(mechanism.initial==100)].sort_values('rule')
            ax.errorbar(a.SIRminusSPIR*100,a.rule,xerr=[100*(a.SIRminusSPIR-a.lower99),100*(a.upper99-a.SIRminusSPIR)],fmt='o',capsize=4)
            ax.axvline(0,color='black',ls='--');ax.set_yticks([0,1,2]);ax.set_yticklabels(['元の規則','自己発症で作動なし','隔離後の自己作動なし'],fontsize=8)
            ax.set_xlabel('SIR − SPIR（百分率ポイント）');ax.set_title(f'P={p:.2f}');ax.grid(alpha=.2)
        fig.text(.06,.075,'自己発症時の周囲隔離が逆転に関与する証拠。ただし、感染元への隔離と他の隣人への隔離の寄与までは分離していない。',fontsize=10)
        save(pdf,fig,'自己発症時の規則と差の符号')

        fig,axes=page('数学的な存在証明：星形でSIRの期待値が上回る',
            'ER4とは別の、中心1人と葉だけからなる有限グラフを使う。初期1人は非observerから一様に選ぶ。\n'
            '同じモデル1、μ=μ₁=μ₂=1、SPIR λ₁=λ₂=1/3、SIR λ=7/9。両方のPは厳密に7/16。')
        ax=axes[0,0];m,k=13,6;angle=np.linspace(0,2*np.pi,m+k,endpoint=False)
        for j,t in enumerate(angle):
            x,y=np.cos(t),np.sin(t);ax.plot([0,x],[0,y],color='#bbbbbb',zorder=1)
            ax.scatter([x],[y],s=110,color='#0072b2' if j<m else '#d55e00',zorder=2)
        ax.scatter([0],[0],s=180,color='#0072b2');ax.text(0,-.17,'中心A',ha='center',fontsize=11)
        ax.set_title('20ノード：非observerの葉13人＋observerの葉6人');ax.set_aspect('equal');ax.axis('off')
        ax.text(0,-1.25,'青：非observer　橙：observer\nobserver割合0.3、実測平均次数1.9（ER4ではない）',ha='center',fontsize=10)
        ax=axes[0,1];vals=[505/128,719205254741/203946975232]
        ax.bar(['SIR','SPIR'],vals,color=['#555555','#d55e00']);ax.set_ylim(0,5);ax.set_ylabel('最終感染人数の厳密な期待値')
        for j,v in enumerate(vals):ax.text(j,v+.08,f'{v:.9f}',ha='center',fontsize=12)
        ax.set_title('試行平均ではなく、有限連鎖を分数で計算')
        fig.text(.06,.075,r'$E[R_{SIR}]-E[R_{SPIR}]=85429295979/203946975232>0$',fontsize=15)
        save(pdf,fig,'有限星形の厳密な存在証明')

        fig=plt.figure(figsize=(12,8.5));fig.text(.06,.94,'分数だけで差の符号を決める：証明の計算',fontsize=19)
        fig.text(.06,.81,
            '非observerの葉m人、observerの葉k人。l=1/3、P=7/16。中心がPで、observer葉j人がPの状態を考える。\n'
            'F_j：対象の非observer葉に最後まで感染させない確率。C_j：これから感染するobserver葉の人数の期待値。\n'
            'observer自身の発症は中心を隔離する。中心がIになった後も、隔離済みobserverの発症が中心を隔離する。',fontsize=11,linespacing=1.55)
        fig.text(.08,.68,r'$G_j=(1+j)/(l+1+j)$',fontsize=17)
        fig.text(.08,.58,r'$F_j=\frac{(k-j)lF_{j+1}+G_j+j}{(k-j+1)l+1+j},\quad C_j=\frac{(k-j)l(1+C_{j+1})}{(k-j)l+1+j}$',fontsize=16)
        fig.text(.06,.50,'j=kから0へ後ろ向きに計算し、T=1−F₀、C=C₀とする。Tは中心から非observer葉への感染確率。',fontsize=11)
        fig.text(.08,.41,r'$E[R_{SIR}]=1+\frac{2mP+m(m-1)P^2}{m+1}$',fontsize=17)
        fig.text(.08,.30,r'$E[R_{SPIR}]=\frac{1+C+mT+m\{1+P[1+C+(m-1)T]\}}{m+1}$',fontsize=17)
        fig.text(.06,.12,
            'm=7、k=1では差=757/35840>0。別実装の9ノード全状態CTMCとも一致した。\n'
            'm=13、k=6では差=85429295979/203946975232>0。observer割合も0.3になる。\n'
            '各式の導出、初期感染者を一様に選ぶ平均化、厳密な分数値は別添の証明文書に記載。\n'
            'STAR_COUNTEREXAMPLE_PROOF_JA.md と prove_reversal_star.py で追跡・再計算できる。',fontsize=11,linespacing=1.6)
        save(pdf,fig,'星形の存在証明の計算式')

        fig,axes=page('存在証明の独立照合と、その適用範囲',
            '9ノードは別実装の全状態CTMCも計算。9・20ノードそれぞれ各モデル10万試行で実装を照合した。\n'
            '点はシミュレーション平均、誤差棒は95％区間、黒横線が分数から得た厳密期待値。試行結果は証明そのものではない。')
        for ax,n in zip(axes.flat,[9,20]):
            a=star_checks[star_checks.N==n].set_index('mode').loc[['SIR_I','SPIR_P']]
            ax.errorbar([0,1],a.sampleMean,yerr=1.96*a.SE,fmt='o',capsize=4,color='#d55e00',label='10万試行の平均')
            for j,value in enumerate(a.analyticMean):ax.hlines(value,j-.12,j+.12,color='black',linewidth=2)
            ax.set_xticks([0,1]);ax.set_xticklabels(['SIR','SPIR']);ax.set_title(f'N={n}');ax.set_ylabel('最終感染人数の期待値・平均');ax.legend();ax.grid(alpha=.2)
        fig.text(.06,.075,'証明したのは、指定した有限グラフで期待値がSIR>SPIRとなること。ER4のアンサンブル平均や無限サイズの定理ではない。',fontsize=10)
        save(pdf,fig,'星形の照合と証明の範囲')

        fig=plt.figure(figsize=(12,8.5));fig.text(.06,.94,'今回の結論：再現性と数学的証明を分ける',fontsize=20)
        lines=['主検証（10万ノード、初期100人、φ=.3、モデル1、λ比・μ比1:1）：']
        for p in [.4,.5]:
            a=get(100000,p,100);b=get(100000,p,100,'SPIR_P');e=effect(100000,p,100)
            lines += [f'  P={p:.2f}：SIR {a.meanR:,.2f}人、SPIR {b.meanR:,.2f}人。',
                f'  SIR−SPIR＝{100*e.difference:.4f}ポイント、graphに基づく近似99％区間 [{100*e.lower99:.4f}, {100*e.upper99:.4f}]。',
                f'  正の差は{int(e.positiveGraphs)}/8 graph。各graph1,000回の新規計算。']
        lines += ['', '再現性として確認したこと：',
            '・元の1graph・100試行の偶然だけでは説明しにくい差が、独立な8graphで再現した。',
            '・ノード数、初期人数、初期状態、分布、広がる確率と条件付き規模を別々に測定した。',
            '・初期0.1％を保った30万ノードでも、P=.4/.5とも8/8graphでSIRが上回った。',
            '・初期1人でも、3つのサイズ・P=.4/.5の各条件で8/8graphの平均差が正だった。',
            '・新しい計算方式と従来方式を、独立CTMCと10万ノードの追加計算で照合した。',
            '・自己発症時の作動を除く診断では、全8graphでSPIRが上回る向きに変わった。',
            '  隔離後の自己再作動だけを除くと差は縮むが、SIRが上回る結果は残った。',
            '・別の有限星形グラフでは、分数の厳密計算でSIR>SPIRの期待値の存在を示した。','',
            'まだ証明していないこと：',
            '・全条件でSIRが上回ること。実際に交差後や小グラフではSPIRが上回る。',
            '・無限サイズでの大小関係や、転移点そのものの移動。',
            '・ER4のアンサンブル平均についての厳密な定理。星形の存在証明とは区別する。',
            '・現象の新規性、既存研究との関係、逆転を生む機構の完全な因果分解。','',
            '有限星形での存在を数学的に示し、ER4の指定条件では大規模計算で再現した。',
            'すべての条件や無限サイズでの証明、新規性の確認まで完成したとは断定しない。']
        fig.text(.06,.09,'\n'.join(lines),fontsize=11,linespacing=1.45);save(pdf,fig,'結論と残る課題')

    count=int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={path}',f'-sPDFFile={path}','-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip());assert count==len(index)
    pd.DataFrame(index).to_csv(OUT/'page_index.csv',index=False)
    for name in ['notebooks/analyze_reversal_verification.py','notebooks/report_reversal_verification.py','notebooks/audit_reversal_large_crosscheck.py','notebooks/audit_reversal_mechanism.py','notebooks/prove_reversal_star.py','docs/observer-model/SIR_GREATER_SPIR_STAR_PROOF_20261103.md']:
        target=OUT/'source_snapshot'/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes((ROOT/name).read_bytes())
    verify.update(report_created_at=datetime.now().astimezone().isoformat(),pdf=str(path),pages=count,pdf_sha256=sha(path),large_algorithm_crosscheck=large_verify,mechanism_diagnostics=mechanism_verify,
        mathematical_proof_of_reversal=True,mathematical_scope='Existence of E[R_SIR]>E[R_SPIR] on the specified finite stars only. Not universal, ER ensemble-average, or infinite-size theorem.',
        star_rational_counterexamples=star_proof,star_validation_runs=400000,star_validation_raw_sha256=star_hash,
        star_network_sha256={p.name:sha(p) for p in (OUT/'networks').glob('star_*.bin')},
        final_source_sha256={p.relative_to(OUT/'source_snapshot').as_posix():sha(p) for p in (OUT/'source_snapshot').rglob('*') if p.is_file()})
    (OUT/'verification.json').write_text(json.dumps(verify,ensure_ascii=False,indent=2)+'\n')
    (OUT/'README.md').write_text('# SIR>SPIRの独立再現検証\n\n'
        '説明付きPDF: SIR_greater_than_SPIR_verification_ja.pdf\n'
        '主計算363200試行、24graph（各Nに8graph）、最大N300000、主条件各graph1000試行。\n'
        '予想と判定: predictions.json。全計画plan.csv。個別counts/seeds/初期ノード: points/*.csv.gz。\n'
        'summary.csv、summary_by_graph.csv、paired_differences.csv、paired_differences_by_graph.csv、primary_confirmatory_results.csv。\n'
        '新規Gillespie720000試行と旧棄却法480000試行は独立CTMCとの照合用で、主計算には含めない。\n'
        '10万ノードの別方式照合は追加16000試行、large_algorithm_crosscheck.csvに保存。主計算と区別。\n'
        '自己発症規則の切り分けは追加64000試行、事前の独立CTMC検証160000試行。mechanism_prediction.json、mechanism_points/、mechanism_summary.csv。\n'
        '事前指定6/7ノード探索360ケースはexact_search.csv。そこでは未発見だが、後の星形構成で厳密な有限反例を導出した。\n'
        'star_rational_proof.jsonに分数計算、star_checks.csvに別実装照合。9ノードは全状態CTMCでも一致。20ノードは星形対称性の厳密な縮約。\n'
        '存在証明全文: docs/observer-model/SIR_GREATER_SPIR_STAR_PROOF_20261103.md。星形検証400000試行は主計算と区別。\n'
        '数値的再現性の証拠と数学的証明を区別。初期IのSPIRは初期世代の辺感染確率が低いことに注意。\n')
    print(json.dumps(dict(pdf=str(path),pages=count,production_runs=363200,primary_results=primary.to_dict('records')),ensure_ascii=False,indent=2))


if __name__=='__main__':main()
