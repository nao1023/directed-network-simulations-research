"""Japanese report for the fixed-P transition pilot; complete measured data only."""
from pathlib import Path
from datetime import datetime
import json
import hashlib
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/transition_fixedP_pilot_20261031'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    completion=json.loads((OUT/'SIMULATION_COMPLETE.json').read_text())
    for name,h in completion['raw_sha256'].items():assert sha(OUT/name)==h
    for name,h in completion['graph_sha256'].items():assert sha(OUT/'networks'/name)==h
    for name,h in completion['observer_masks_sha256'].items():assert sha(OUT/'networks'/name)==h
    for name,h in json.loads((OUT/'source_manifest.json').read_text()).items():
        assert sha(ROOT/name)==h and sha(OUT/'source_snapshot'/name)==h
    for name in ['notebooks/extend_transition_interior.py','notebooks/report_transition_fixedP.py']:
        target=OUT/'source_snapshot'/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes((ROOT/name).read_bytes())
    d=pd.read_csv(OUT/'summary.csv');by_graph=pd.read_csv(OUT/'summary_by_graph.csv')
    audit=pd.read_csv(OUT/'network_audit.csv');validation=pd.read_csv(OUT/'weighted_validation.csv')
    assert len(validation)==26
    assert ((validation.sampleMean-validation.exactMean).abs()<=6*validation.standardError+.003).all()
    selected=json.loads((OUT/'selected_fixed_points.json').read_text())['points']
    raw=pd.concat([pd.read_csv(OUT/name) for name in completion['raw_sha256']],ignore_index=True)
    assert len(raw)==completion['production_runs']
    assert (raw.Sfinal+raw.Pfinal+raw.Ifinal+raw.recovered==raw.N).all()
    assert raw.Pfinal.eq(0).all() and raw.Ifinal.eq(0).all()
    assert raw.groupby(['N','graph','phi','P','run']).initialNode.nunique().max()==1
    assert raw.selfDetections.eq(raw.infectedObservers).all()
    def at(n,z,model='SIR',mu=1,f=0,frame=d):
        a=frame[(frame.N==n)&np.isclose(frame.phi,z['phi'])&np.isclose(frame.P,z['P'])&(frame.model==model)&np.isclose(frame.mu1,mu)&np.isclose(frame.f,f)]
        assert len(a)==1,(n,z,model,mu,f)
        return a.iloc[0]
    evidence=[]
    for z in selected:
        for n in [2000,8000]:
            sir=at(n,z)
            for mu,f in [(1,.5),(.01,.9),(1,.9),(100,.9),(.01,1),(1,1),(100,1)]:
                sp=at(n,z,'SPIR',mu,f)
                evidence.append(dict(N=n,phi=z['phi'],P=z['P'],mu1=mu,f=f,
                    SIR_meanR=sir.meanR,SPIR_meanR=sp.meanR,SIR_large5=sir.large5,SPIR_large5=sp.large5,
                    SIR_upper95=sir.upper5,SPIR_lower95=sp.lower5,SPIR_upper95=sp.upper5))
    pd.DataFrame(evidence).to_csv(OUT/'focused_comparison.csv',index=False)
    crossings=[]
    for z in selected:
        for mu in [.01,1,100]:
            s=d[(d.N==2000)&np.isclose(d.phi,z['phi'])&np.isclose(d.P,z['P'])&(d.model=='SPIR')&np.isclose(d.mu1,mu)].sort_values('f')
            hits=s[s.large5>=.1]
            if len(hits):
                high=hits.iloc[0];before=s[s.f<high.f]
                low=float(before.f.max()) if len(before) else np.nan
                crossings.append(dict(phi=z['phi'],P=z['P'],mu1=mu,last_lower_f=low,first_ge10percent_f=float(high.f),
                    empirical_probability=float(high.large5),Wilson_lower=float(high.lower5),Wilson_upper=float(high.upper5),
                    note='sampled crossing bracket, not confidence interval or critical point'))
            else:crossings.append(dict(phi=z['phi'],P=z['P'],mu1=mu,note='no crossing on measured grid'))
    pd.DataFrame(crossings).to_csv(OUT/'operational_crossing_brackets.csv',index=False)

    font=FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family':font.get_name(),'font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42})
    output=OUT/'fixedP_transition_pilot_ja.pdf';index=[]
    def page(title,text,rows=2,cols=2):
        fig=plt.figure(figsize=(11.69,8.27));fig.text(.065,.95,title,fontsize=17)
        fig.text(.065,.84,text,fontsize=10,linespacing=1.5)
        axes=fig.subplots(rows,cols,squeeze=False,gridspec_kw=dict(left=.09,right=.96,bottom=.11,top=.74,wspace=.30,hspace=.48))
        return fig,axes
    def save(pdf,fig,title):
        index.append(dict(page=len(index)+1,title=title));fig.text(.065,.035,f'ER4・モデル1・初期感染1人。3graph×各100試行。  {len(index)}',fontsize=8)
        pdf.savefig(fig)
        if len(index) in [4,6,9,11]:fig.savefig(OUT/f'preview_{len(index):02d}.png',dpi=105)
        plt.close(fig)
    def bars(ax,s,metric,label):
        ax.plot(s.P,s[metric],'o-',markersize=3,label=label)
        if metric=='large5':ax.fill_between(s.P,s.lower5,s.upper5,alpha=.13)
        ax.grid(alpha=.2)

    with PdfPages(output) as pdf:
        fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.93,'SIRが広がりにくいφ・Pを固定したSPIRの検証',fontsize=20)
        text=(
            '焦点：同じobserver割合φ、同じ1辺感染確率Pで、P期の感染力と発症の速さを変える。\n\n'
            'ネットワーク：ER、平均次数目標4。N=2,000と8,000、それぞれ独立な3graph。\n'
            '初期感染：非observerから1人。SIRはI、SPIRはPとして開始。\n'
            'observer：隣の新しいIと自身の発症を即座に認識。自身と、引き金のI以外の隣人を隔離。\n'
            '隔離状態とS/P/I/Rは別管理。隔離中のP/Iも回復まで進める。監視は隔離後も継続。\n\n'
            '① SIRのP走査と境目付近の0.01刻みの追加測定を行い、事前の基準で固定点を選んだ。\n'
            '   φ=0.3、P=0.35 と φ=0.5、P=0.55。\n'
            '② μ₂=1、μ₁=0.01〜100、P期感染確率qを0〜Pまで走査。各点でλ₂も調整しPを固定。\n'
            '③ 一部の境目でqを細かく測定し、N=8,000でも指定した条件を確認。\n'
            '④ λ₁・λ₂が両方正の条件を、事後に追加検証した。追加前に予想を別保存。\n\n'
            f'主計算は合計{completion["production_runs"]:,}試行。独立CTMCとの照合260,000試行は別枠。\n'
            '「全体の5％以上へ広がる確率」を主な有限サイズ指標とし、1％・10％基準も保存。\n'
            '確率の帯・誤差棒はWilsonの95％区間。固定3graph上の試行変動を表す。\n\n'
            '今回の結果は、感染の広がり方が変わる証拠。無限サイズの転移点を特定した結果ではない。'
        )
        fig.text(.07,.16,text,fontsize=12,linespacing=1.6);save(pdf,fig,'目的・設定・手順')

        fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.93,'同じPを保つ率の設定と実装検証',fontsize=19)
        fig.text(.07,.78,'P：介入がない1辺を最終的に感染が通る確率。φ：observerの割合。\nq：P状態の間にその1辺を感染が通る確率。P状態の名前と横軸Pは区別します。',fontsize=12,linespacing=1.5)
        fig.text(.09,.65,r'$q=fP,\quad \lambda_1=\mu_1 q/(1-q),\quad \lambda_2=(P-q)/(1-P),\quad \mu_2=1$',fontsize=17)
        fig.text(.09,.54,r'$P=1-\frac{\mu_1}{\mu_1+\lambda_1}\frac{\mu_2}{\mu_2+\lambda_2}$',fontsize=19)
        fig.text(.07,.12,
            'f=0：λ₁=0。f=1：λ₂=0。0<f<1ではλ₁・λ₂が両方正になる。\n'
            'μ₁=0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100。P期の平均時間は1/μ₁。\n'
            'f=0, 0.1, 0.25, 0.5, 0.75, 0.9, 1を測定。一部でfを追加測定。\n\n'
            '実装：P由来の感染率λ₁×候補数、I由来の感染率λ₂×候補数を分けた正確なGillespie法。\n'
            '極端な率の比でも棄却を繰り返さない。従来の本計算コードは変更していない。\n'
            '4ノードの全状態・全イベントを別にたどったCTMC期待値と26条件で照合。\n'
            'μ₁=0.01/100、両端を含む26万試行が事前基準を満たした。\n'
            '毎イベントの感染候補・健康状態の整合、ゼロ感染率、使い回しも確認。\n'
            'f=1では感染・発症の時計が同じ比率で速くなり、最終人数の分布はμ₁によらない。\n'
            'この端点のμ₁間の違いは、有限試行のばらつきとして解釈する。',fontsize=11,linespacing=1.6)
        save(pdf,fig,'率の設定とコード検証')

        fig,axes=page('生成ネットワークの監査と独立計算との照合',
            '感染計算前に実測平均次数、単純性、最大連結成分を確認。有限Nなので平均次数は厳密な4には固定していない。\n'
            '下段右はシミュレーション平均−独立CTMC期待値。区間は試行平均の正規近似95％。')
        for ax,col,title in [(axes[0,0],'meanDegree','実測平均次数'),(axes[0,1],'giantFraction','最大連結成分の割合')]:
            for n in [2000,8000]:
                a=audit[audit.N==n];ax.plot(a.graph,a[col],'o-',label=f'N={n:,}')
            ax.set_xticks([0,1,2]);ax.set_xlabel('graph番号');ax.set_title(title);ax.legend();ax.grid(alpha=.2)
        axes[1,0].axis('off');tbl=axes[1,0].table(cellText=[[int(r.N),int(r.graph),int(r.edges),f'{r.meanDegree:.4f}',int(r.giantSize)] for r in audit.itertuples()],
            colLabels=['N','graph','辺数','平均次数','最大成分'],cellLoc='center',loc='center');tbl.auto_set_font_size(False);tbl.set_fontsize(8);tbl.scale(1,1.4)
        axes[1,1].errorbar(np.arange(len(validation)),validation.sampleMean-validation.exactMean,yerr=1.96*validation.standardError,fmt='.',capsize=2)
        axes[1,1].axhline(0,color='black');axes[1,1].set_xlabel('検証条件');axes[1,1].set_ylabel('人数差');save(pdf,fig,'ネットワークと独立CTMC監査')

        fig,axes=page('SIRの広がり始めを先に測定',
            '上段：最終人数が5％以上になる確率。下段：最終感染割合の平均。初期1人からの早期終息を含む。\n'
            '図は実測点のみ。固定点の選択は「平均1％以下、5％以上へ広がる確率のWilson上限5％以下、P≤0.8」。',2,3)
        for col,phi in enumerate([.1,.3,.5]):
            s=d[(d.N==2000)&(d.phi==phi)&(d.model=='SIR')].sort_values('P')
            bars(axes[0,col],s,'large5','SIR');bars(axes[1,col],s,'meanFraction','SIR')
            axes[0,col].set_title(f'φ={phi}');axes[0,col].set_ylim(0,1)
            axes[0,col].set_ylabel('5％以上へ広がる確率');axes[1,col].set_ylabel('平均R∞');axes[1,col].set_xlabel('1辺感染確率 P')
            for z in selected:
                if phi==z['phi']:
                    for row in [0,1]:axes[row,col].axvline(z['P'],color='#d55e00',ls='--')
        save(pdf,fig,'SIRのP走査と固定点選択')

        fig,axes=page('選んだSIRの固定点の周辺を確認',
            '赤線がSPIR走査に使う固定P。SIRが「絶対に広がらない」とは断定せず、試行頻度と95％区間を示す。\n'
            '各点300試行。0回でも確率0とは確定しない。',1,2)
        for ax,z in zip(axes.flat,selected):
            s=d[(d.N==2000)&np.isclose(d.phi,z['phi'])&(d.model=='SIR')].sort_values('P')
            s=s[(s.P>=z['P']-.1)&(s.P<=z['P']+.15)];bars(ax,s,'large5','SIR')
            ax.axvline(z['P'],color='#d55e00',ls='--',label=f'固定P={z["P"]:.2f}');ax.axhline(.05,color='gray',ls=':')
            ax.set_title(f'φ={z["phi"]}');ax.set_xlabel('P');ax.set_ylabel('5％以上へ広がる確率');ax.legend()
        save(pdf,fig,'SIR固定点付近の詳細')

        base_fs=[0,.1,.25,.5,.75,.9,1];mus=[.01,.03,.1,.3,1,3,10,30,100]
        for z in selected:
            sir=at(2000,z)
            fig,axes=page(f'固定φ={z["phi"]}・P={z["P"]:.2f}：SPIRの全走査',
                f'SIRの平均R∞={sir.meanFraction:.4f}、5％以上へ広がる確率={sir.large5:.3f}。各SPIRセル300試行。\n'
                '横軸f=q/P、縦軸μ₁。確率の色範囲は0〜1で共通。fを増やすとP期への配分が増え、λ₂は小さくなる。')
            sub=d[(d.N==2000)&np.isclose(d.phi,z['phi'])&np.isclose(d.P,z['P'])&(d.model=='SPIR')]
            for ax,metric,title in zip(axes.flat,['large1','large5','large10','meanFraction'],['最終1％以上の確率','最終5％以上の確率','最終10％以上の確率','平均R∞']):
                a=sub[sub.f.isin(base_fs)].pivot(index='mu1',columns='f',values=metric).reindex(index=mus,columns=base_fs)
                vmax=1 if metric.startswith('large') else float(d[(d.N==2000)&(d.model=='SPIR')].meanFraction.max())
                im=ax.imshow(a.to_numpy(),origin='lower',aspect='auto',vmin=0,vmax=vmax,cmap='viridis')
                ax.set_xticks(range(7));ax.set_xticklabels(base_fs);ax.set_yticks(range(9));ax.set_yticklabels(mus)
                ax.set_xlabel('f＝q/P');ax.set_ylabel('μ₁');ax.set_title(title);fig.colorbar(im,ax=ax,pad=.02)
            save(pdf,fig,f'φ={z["phi"]}のSPIR全走査')

        fig,axes=page('μ₁ごとの変化と、細かく測った境目',
            'μ₁=0.01、1、100について、観測された確率10％の横切り付近でfを追加測定。\n'
            'この横切りは便宜的な有限サイズ指標。線の交点を無限サイズの転移点とは呼ばない。')
        for row,z in enumerate(selected):
            for mu,color in [(.01,'#0072b2'),(1,'#d55e00'),(100,'#009e73')]:
                s=d[(d.N==2000)&np.isclose(d.phi,z['phi'])&np.isclose(d.P,z['P'])&(d.model=='SPIR')&np.isclose(d.mu1,mu)].sort_values('f')
                axes[row,0].plot(s.f,s.large5,'o-',color=color,label=f'μ₁={mu}',markersize=3)
                axes[row,0].fill_between(s.f,s.lower5,s.upper5,color=color,alpha=.08)
                axes[row,1].plot(s.f,s.meanFraction,'o-',color=color,label=f'μ₁={mu}',markersize=3)
            sir=at(2000,z);axes[row,0].axhline(sir.large5,color='black',ls='--',label='SIR');axes[row,1].axhline(sir.meanFraction,color='black',ls='--',label='SIR')
            for col in [0,1]:axes[row,col].set_xlabel('f＝q/P');axes[row,col].set_title(f'φ={z["phi"]}、P={z["P"]:.2f}');axes[row,col].legend(fontsize=8);axes[row,col].grid(alpha=.2)
            axes[row,0].set_ylabel('5％以上へ広がる確率');axes[row,1].set_ylabel('平均R∞')
        save(pdf,fig,'fの追加測定とμ1比較')

        fig,axes=page('ノード数を2,000から8,000に増やした確認',
            '初期はどちらも1人。λ₁=λ₂の比較ではなく、fを固定した比較。各サイズで独立な3graph。\n'
            'f=1はλ₂=0の端点、f=0.9はλ₁・λ₂が両方正。μ₁=1の例を表示。')
        for row,z in enumerate(selected):
            for model,mu,f,label,color in [('SIR',1,0,'SIR','black'),('SPIR',1,.5,'SPIR f=.5','#999999'),('SPIR',1,.9,'SPIR f=.9','#d55e00'),('SPIR',1,1,'SPIR f=1','#0072b2')]:
                vals=[at(n,z,model,mu,f) for n in [2000,8000]]
                axes[row,0].errorbar([2000,8000],[v.large5 for v in vals],
                    yerr=[[v.large5-v.lower5 for v in vals],[v.upper5-v.large5 for v in vals]],fmt='o-',label=label,color=color,capsize=3)
                axes[row,1].plot([2000,8000],[v.meanFraction for v in vals],'o-',label=label,color=color)
            for col in [0,1]:axes[row,col].set_xticks([2000,8000]);axes[row,col].set_xlabel('ノード数N');axes[row,col].set_title(f'φ={z["phi"]}、P={z["P"]:.2f}');axes[row,col].legend(fontsize=8);axes[row,col].grid(alpha=.2)
            axes[row,0].set_ylabel('5％以上へ広がる確率');axes[row,1].set_ylabel('平均R∞')
        save(pdf,fig,'有限サイズの確認')

        fig,axes=page('8,000ノード・両方の感染率が正の条件',
            '追加検証：f=0.9に固定しμ₁を変えた。λ₁・λ₂が両方正である。点は300試行、誤差棒はWilson95％区間。\n'
            'φ=0.3側で広がらなかった結果も併記。強い例だけを切り出さず、選んだ2条件を同じ手順で確認した。',1,2)
        for ax,z in zip(axes.flat,selected):
            vals=[at(8000,z,'SPIR',m,.9) for m in [.01,1,100]];sir=at(8000,z)
            ax.errorbar([.01,1,100],[v.large5 for v in vals],yerr=[[v.large5-v.lower5 for v in vals],[v.upper5-v.large5 for v in vals]],fmt='o-',capsize=4,color='#d55e00')
            ax.axhline(sir.large5,color='black',ls='--',label='SIR');ax.axhspan(sir.lower5,sir.upper5,color='black',alpha=.08)
            ax.set_xscale('log');ax.set_xlabel('μ₁');ax.set_ylabel('5％以上へ広がる確率');ax.set_title(f'φ={z["phi"]}、P={z["P"]:.2f}');ax.legend();ax.grid(alpha=.2)
        save(pdf,fig,'端点以外の追加確認')

        fig,axes=page('graphごとの差：8,000ノード',
            'SIRとSPIR（μ₁=1、f=0.9/1）を各graph100試行で比較。全体平均だけでなくgraph間変動も表示する。\n'
            '1％基準と5％基準は別の指標。有限サイズの境目付近では判定が基準にも影響される。')
        for row,z in enumerate(selected):
            for model,f,label,color,offset in [('SIR',0,'SIR','black',-.08),('SPIR',.9,'SPIR f=.9','#d55e00',0),('SPIR',1,'SPIR f=1','#0072b2',.08)]:
                s=by_graph[(by_graph.N==8000)&np.isclose(by_graph.phi,z['phi'])&np.isclose(by_graph.P,z['P'])&(by_graph.model==model)&(by_graph.mu1==1)&np.isclose(by_graph.f,f)].sort_values('graph')
                axes[row,0].plot(s.graph+offset,s.large1,'o',label=label,color=color)
                axes[row,1].errorbar(s.graph+offset,s.large5,yerr=[s.large5-s.lower5,s.upper5-s.large5],fmt='o',label=label,color=color,capsize=3)
            for col in [0,1]:axes[row,col].set_xticks([0,1,2]);axes[row,col].set_xlabel('graph番号');axes[row,col].set_title(f'φ={z["phi"]}、P={z["P"]:.2f}');axes[row,col].legend(fontsize=8);axes[row,col].grid(alpha=.2)
            axes[row,0].set_ylabel('1％以上へ広がる確率');axes[row,1].set_ylabel('5％以上へ広がる確率')
        save(pdf,fig,'graphごとの結果')

        fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.93,'結果と、転移点について言える範囲',fontsize=20)
        lines=[]
        for z in selected:
            sir=at(8000,z);sp=at(8000,z,'SPIR',.01,.9);end=at(8000,z,'SPIR',1,1)
            lines += [f'φ={z["phi"]}、P={z["P"]:.2f}、N=8,000：',
                f'  SIR：平均{sir.meanR:.2f}人、400人以上 {round(sir.large5*300)}/300試行（{sir.large5:.1%}）。',
                f'  SPIR μ₁=.01、f=.9：平均{sp.meanR:.2f}人、400人以上 {round(sp.large5*300)}/300（{sp.large5:.1%}）。',
                f'  SPIR μ₁=1、f=1：平均{end.meanR:.2f}人、400人以上 {round(end.large5*300)}/300（{end.large5:.1%}）。','']
        lines += ['今回確認できたこと：',
            '・SIRで大きな感染が少ない固定条件でも、SPIRのパラメータによっては大きな感染が増えた。',
            '・λ₂=0の端点に限らず、λ₁・λ₂が両方正の条件でも確認できた。',
            '・一方、選んだ条件のすべてで増えたわけではない。φ=.3、P=.35では増加が小さかった。','',
            'まだ断定できないこと：',
            '・今回の2サイズだけでは、無限サイズの転移点の移動量は決められない。',
            '・SIRで0/300回という結果は、真の確率0を意味しない（Wilson95％上限約1.26％）。',
            '・初期P/Iの違いを含む現在の定義での比較。初期をIに統一したSPIRは別の実験になる。',
            '・多数条件の探索なので、個々の区間は多重比較補正済みではない。','',
            '次に転移点を求めるなら：選んだφでPを細かく走査し、さらに大きい複数N・graph数で',
            '大規模感染確率、条件付き感染割合、有限サイズの変化を同時に追う必要がある。']
        fig.text(.07,.10,'\n'.join(lines),fontsize=11,linespacing=1.5);save(pdf,fig,'結果と限界')

    count=int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={output}',f'-sPDFFile={output}','-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())
    assert count==len(index)
    pd.DataFrame(index).to_csv(OUT/'page_index.csv',index=False)
    manifest=json.loads((OUT/'source_manifest.json').read_text())
    for name in ['notebooks/extend_transition_interior.py','notebooks/report_transition_fixedP.py']:manifest[name]=sha(ROOT/name)
    (OUT/'final_source_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    result=dict(completed_at=datetime.now().astimezone().isoformat(),production_runs=completion['production_runs'],validation_runs=260000,
                pdf=str(output),pdf_pages=count,pdf_sha256=sha(output),raw_graph_source_hashes_checked=True,
                state_conservation_checked=True,rate_reconstruction_checked=True,initial_eligibility_checked=True,
                selected_fixed_points=selected,finite_size_only=True)
    (OUT/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    (OUT/'STATUS.json').write_text(json.dumps(dict(stage='complete',**result),ensure_ascii=False,indent=2)+'\n')
    (OUT/'README.md').write_text('# 固定φ・PでのSPIR小規模走査\n\n'
        '説明付きPDF: fixedP_transition_pilot_ja.pdf。初期1人、ER4、モデル1、N=2000/8000、各3graph。\n'
        '予想: predictions.json。選択規則と判定指標、追加測定規則を計算前に記録。\n'
        '適応的な端点以外の追加検証は interior_confirmation_prediction.json に事前記録。\n'
        '主計算63,000試行。独立CTMC検証260,000試行は主計算と区別。\n'
        'summary.csv/summary_by_graph.csv: 全条件とgraph別集計。各 *_raw.csv: 個別人数、seed、初期ノード、率。\n'
        'focused_comparison.csv: SIR/SPIRの比較。operational_crossing_brackets.csv: 確率10％の測定上の横切り。\n'
        '数値的横切りは有限サイズの指標であり、無限サイズの臨界点やその信頼区間ではない。\n'
        'source_snapshot、network_audit.csv、検証データ、ファイルhashを保存。以前の実験は上書きしない。\n')
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
