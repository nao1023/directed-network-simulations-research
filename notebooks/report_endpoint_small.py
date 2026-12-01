"""Audit and summarize the endpoint pilot and independent reference; all figures preceded by explanations."""
from pathlib import Path
from datetime import datetime
import hashlib
import json
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'out/endpoint_small_20261031'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    d = pd.read_csv(OUT / 'raw.csv', dtype={'initialNodes': str})
    assert (OUT / 'SIMULATION_COMPLETE').exists() and len(d) == 52800
    keys = ['graph', 'initial', 'P', 'intervention', 'model', 'alpha', 'muRatio']
    counts = d.groupby(keys).size()
    assert len(counts) == 528 and (counts == 100).all()
    assert (d.recovered == d.initial + d.transmissions).all()
    assert ((d.recovered >= d.initial) & (d.recovered <= 2000)).all()
    assert d.groupby(['graph', 'initial', 'P', 'run']).initialNodes.nunique().max() == 1
    assert ((d.loc[(d.model == 'SIR') & d.intervention, 'infectedObservers']) == 0).all()
    assert (d.loc[d.alpha == 0, 'lambda1'] == 0).all()
    assert (d.loc[d.alpha == 1, 'lambda2'] == 0).all()
    p = np.where(d.model == 'SIR', d.lambda2 / (d.lambda2 + d.mu2),
                 1 - d.mu1 / (d.mu1 + d.lambda1) * d.mu2 / (d.mu2 + d.lambda2))
    assert np.max(abs(p - d.P)) < 1e-10
    for graph, rows in d.groupby('graph'):
        observer = pd.read_csv(OUT / f'networks/observers_{graph[-1]}.csv').observer.to_numpy()
        for initial, text in rows[['initial', 'initialNodes']].drop_duplicates().itertuples(index=False, name=None):
            nodes = np.array([int(x) for x in text.split(';')])
            assert len(nodes) == initial and len(set(nodes)) == initial and not observer[nodes].any()
    manifest = json.loads((OUT / 'source_manifest.json').read_text())
    for name, digest in manifest.items():
        assert sha(OUT / 'source_snapshot' / name) == digest
        assert sha(ROOT / name) == digest
    ref_config = json.loads((OUT / 'reference_predictions.json').read_text())
    assert sha(ROOT / 'notebooks/DirectEndpointReference.java') == ref_config['source_sha256']
    ref = pd.read_csv(OUT / 'direct_reference.csv')
    assert len(ref) == 2400 and (ref.groupby(['graph', 'P', 'model']).size() == 200).all()
    exact = pd.read_csv(OUT / 'independent_ctmc.csv')
    assert len(exact) == 66 and ((exact.sampleMeanRecovered-exact.exactMeanRecovered).abs() <= 6*exact.standardError+.003).all()
    direct_check = pd.read_csv(OUT / 'direct_reference_validation.csv')
    assert len(direct_check) == 4 and ((direct_check.sampleMeanRecovered-direct_check.exactMeanRecovered).abs() <= 6*direct_check.standardError+.003).all()

    def aggregate(frame, group):
        s = frame.groupby(group, as_index=False).agg(
            meanR=('recovered', 'mean'), sdR=('recovered', 'std'), runs=('recovered', 'size'),
            meanQuarantinedP=('quarantinedPEvents', 'mean') if 'quarantinedPEvents' in frame else ('recovered', lambda x: np.nan))
        s['se'] = s.sdR / np.sqrt(s.runs)
        s['lower95'] = s.meanR - 1.96*s.se
        s['upper95'] = s.meanR + 1.96*s.se
        return s

    summary = aggregate(d, ['initial', 'P', 'intervention', 'model', 'alpha', 'muRatio'])
    per_graph = aggregate(d, keys)
    summary.to_csv(OUT / 'summary.csv', index=False)
    per_graph.to_csv(OUT / 'summary_by_graph.csv', index=False)
    pairkeys = ['graph', 'initial', 'P', 'run', 'intervention']
    sir = d[d.model == 'SIR'][pairkeys+['recovered']].rename(columns={'recovered': 'sir'})
    pairs = d[d.model != 'SIR'].merge(sir, on=pairkeys, validate='many_to_one')
    pairs['difference'] = pairs.recovered - pairs.sir
    delta = pairs.groupby(['initial', 'P', 'intervention', 'alpha', 'muRatio'], as_index=False).agg(
        difference=('difference', 'mean'), sd=('difference', 'std'), runs=('difference', 'size'))
    delta['se'] = delta.sd / np.sqrt(delta.runs)
    delta['lower95'] = delta.difference - 1.96*delta.se
    delta['upper95'] = delta.difference + 1.96*delta.se
    delta.to_csv(OUT / 'paired_SPIR_minus_SIR.csv', index=False)
    method_rows = []
    for p in [.55, .67]:
        for method, frame in [('optimized', d[(d.initial == 2) & d.intervention]), ('direct', ref)]:
            for graph in ['ER4_0', 'ER4_1', 'ER4_2']:
                a = frame[(frame.graph == graph) & (frame.P == p) & (frame.model == 'SIR')].recovered
                b = frame[(frame.graph == graph) & (frame.P == p) & (frame.model == 'SPIR_a0.5_m3')].recovered
                if method == 'optimized':
                    diff = b.to_numpy() - a.to_numpy()
                    se = diff.std(ddof=1)/np.sqrt(len(diff))
                else:
                    # Streams share initial seeds, so use actual paired trial differences.
                    ar = frame[(frame.graph == graph) & (frame.P == p) & (frame.model == 'SIR')].sort_values('run').recovered.to_numpy()
                    br = frame[(frame.graph == graph) & (frame.P == p) & (frame.model == 'SPIR_a0.5_m3')].sort_values('run').recovered.to_numpy()
                    se = (br-ar).std(ddof=1)/np.sqrt(len(ar))
                method_rows.append(dict(P=p, method=method, graph=graph, SIR=a.mean(), SPIR=b.mean(),
                                        difference=b.mean()-a.mean(), se=se, lower95=b.mean()-a.mean()-1.96*se,
                                        upper95=b.mean()-a.mean()+1.96*se, runs_per_model=len(a)))
    methods = pd.DataFrame(method_rows)
    methods.to_csv(OUT / 'independent_method_comparison.csv', index=False)
    decomposition_rows = []
    for (initial,p,on,model), group in d.groupby(['initial','P','intervention','model']):
        large = group[group.recovered >= 20].recovered
        decomposition_rows.append(dict(initial=initial,P=p,intervention=on,model=model,
            threshold_nodes=20,runs=len(group),major_runs=len(large),major_probability=len(large)/len(group),
            conditional_mean=large.mean(),conditional_se=large.std(ddof=1)/np.sqrt(len(large)) if len(large)>1 else np.nan))
    decomposition=pd.DataFrame(decomposition_rows)
    decomposition.to_csv(OUT/'outbreak_probability_and_size.csv',index=False)
    controls = d.pivot(index=['graph','initial','P','model','alpha','muRatio','run'],columns='intervention',values='recovered').reset_index()
    controls['on_minus_off'] = controls[True]-controls[False]
    controls.to_csv(OUT / 'paired_intervention_ON_minus_OFF.csv', index=False)

    font = FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family': font.get_name(), 'font.size': 10,
                         'axes.unicode_minus': False, 'pdf.fonttype': 42})
    pdf_path = OUT / 'endpoint_small_validation_ja.pdf'
    index = []

    def page(title, explanation, nrows=2, ncols=2):
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(.065, .95, title, fontsize=17)
        fig.text(.065, .84, explanation, fontsize=10, linespacing=1.5)
        axes = fig.subplots(nrows, ncols, squeeze=False,
                            gridspec_kw=dict(left=.09,right=.96,bottom=.10,top=.75,hspace=.45,wspace=.27))
        return fig, axes

    def save(pdf, fig, label):
        index.append(dict(page=len(index)+1, title=label))
        fig.text(.065,.035, f'小規模検証：N=2,000、ER平均次数目標4、observer 30％。各条件100回×3 graph。  {len(index)}', fontsize=8)
        pdf.savefig(fig)
        if len(index) in [4, 10, 11]:
            fig.savefig(OUT / f'preview_{len(index):02d}.png', dpi=105)
        plt.close(fig)

    with PdfPages(pdf_path) as pdf:
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(.07,.93,'SIR・SPIR：両極端と逆転の小規模検証', fontsize=21)
        body = (
            '目的：SPIRの最終感染人数がSIRより少ない結果を、端点・独立計算・複数graphで確認する。\n\n'
            '① 3つのER、各2,000ノード。初期感染2人／100人、各条件100回。計52,800試行。\n'
            '   初期2人は元の100/100,000と同じ0.1％。初期100人は5％なので別条件として扱う。\n'
            '② α=λ₁/(λ₁+λ₂)を0、0.25、0.5、0.75、1へ変える。同じ1辺感染確率Pを保つ。\n'
            '   α=0はλ₁=0、α=1はλ₂=0。μ₁:μ₂=1:1／3:1、μ₁+μ₂=2。SIRはμ=1。\n'
            '③ 介入ONはモデル1、OFFは隔離を全停止。OFFも同じobserver配置と非observer初期候補を使用。\n'
            '④ 4ノードの独立CTMC期待値を66条件で照合。別方式の直接Gillespieも4条件で事前検証。\n'
            '⑤ 逆転を示した2条件を別方式で追加2,400試行。適応的な追加検証であることを記録。\n\n'
            '全試行でS∞+R∞=2,000、P∞=I∞=0。隔離されたP/Iも回復まで追跡しRに数える。\n'
            '主に人数で表示。誤差棒は固定3graph上での試行平均の正規近似95％区間。\n'
            'graphごとの結果も別表示する。3graphのみなのでgraph母集団への一般化は限定的。\n\n'
            'これは小規模の再現検証であり、全ネットワーク・全条件の大小関係を証明するものではない。\n'
            '多数条件を比較した探索結果なので、個々の95％区間を多重比較補正済みとは扱わない。'
        )
        fig.text(.07,.16,body,fontsize=12,linespacing=1.55)
        save(pdf,fig,'実験条件と解釈の範囲')

        audit=pd.read_csv(OUT/'network_audit.csv')
        fig, axes=page('ネットワークと独立CTMCによる検証',
                       '感染計算前に3graphの単純性、実測平均次数、最大連結成分を確認。\n'
                       '右下は独立CTMCの期待値とシミュレーション平均の差。端点を含む全66条件が事前基準を満たした。')
        for ax,col,title in zip(axes.flat[:3],['meanDegree','giantFraction','edges'],['実測平均次数','最大連結成分の割合','辺数']):
            ax.bar(audit.graph,audit[col],color='#4477aa');ax.set_title(title)
        ax=axes.flat[3]
        ax.errorbar(np.arange(len(exact)),exact.sampleMeanRecovered-exact.exactMeanRecovered,yerr=1.96*exact.standardError,fmt='.',ms=3)
        ax.axhline(0,color='black');ax.set_title('シミュレーション平均 − 独立CTMC期待値');ax.set_xlabel('検証条件番号');ax.set_ylabel('人数差')
        save(pdf,fig,'ネットワーク監査と独立CTMC')

        fig,axes=page('λ₂＝0でもobserverの隔離は残る：4ノードでの独立計算',
                       '三角形＋枝の4ノード、observerは1人、初期1人は非observerから一様選択。\n'
                       'α=1ではIに感染力がなくても発症時の認識・周囲隔離が働く。棒は乱数平均ではなくCTMC期待値。',1,2)
        for ax,p in zip(axes.flat,[.4,.67]):
            vals=[];names=[]
            for model,on,name in [('SIR',False,'SIR OFF'),('SPIR_a1.0_m1',False,'λ₂=0 OFF'),('SPIR_a1.0_m1',True,'λ₂=0 ON'),('SIR',True,'SIR ON')]:
                vals.append(exact[(exact.model==model)&(exact.P==p)&(exact.intervention==on)].exactMeanRecovered.iloc[0]);names.append(name)
            ax.bar(names,vals,color=['#777777','#88ccee','#cc6677','black']);ax.set_ylim(0,4);ax.set_title(f'P={p:.2f}');ax.set_ylabel('最終感染人数の期待値')
            for j,v in enumerate(vals):ax.text(j,v+.05,f'{v:.6f}',ha='center',fontsize=9)
        save(pdf,fig,'λ2=0における隔離効果の独立CTMC期待値')

        for initial in [2,100]:
            fig,axes=page(f'両端をつなぐ比較：初期感染{initial}人・介入ON',
                           '横軸αはP期に割り振る感染率の比。左端λ₁=0、中央λ₁=λ₂、右端λ₂=0。\n'
                           '各点でPを同じに保つ。黒破線は通常SIR。線は計算点間の案内であり未測定点を推定した結果ではない。')
            for ax,p in zip(axes.flat,[.4,.55,.67,.8]):
                for mr,c in [(1,'#0072b2'),(3,'#d55e00')]:
                    z=summary[(summary.initial==initial)&(summary.P==p)&summary.intervention&(summary.muRatio==mr)&(summary.alpha>=0)].sort_values('alpha')
                    ax.errorbar(z.alpha,z.meanR,yerr=1.96*z.se,fmt='o-',color=c,label=f'μ₁:μ₂={mr}:1',capsize=2)
                b=summary[(summary.initial==initial)&(summary.P==p)&summary.intervention&(summary.model=='SIR')].iloc[0]
                ax.axhline(b.meanR,color='black',ls='--',label='SIR');ax.axhspan(b.lower95,b.upper95,color='black',alpha=.08)
                ax.set_title(f'P={p:.2f}');ax.set_xlabel('α＝λ₁ / (λ₁＋λ₂)');ax.set_ylabel('最終感染人数');ax.legend(fontsize=8);ax.grid(alpha=.2)
            save(pdf,fig,f'端点から端点への比較：初期{initial}人')
        for initial in [2,100]:
            fig,axes=page(f'SPIR − SIRの人数差：初期感染{initial}人',
                           '同じgraph・初期ノード・試行番号でSPIR−SIRを計算してから平均。0より下がSPIRの感染人数が少ない領域。\n'
                           '誤差棒は試行差の正規近似95％区間。graph間変動は後の図で確認する。')
            for ax,p in zip(axes.flat,[.4,.55,.67,.8]):
                for mr,c in [(1,'#0072b2'),(3,'#d55e00')]:
                    z=delta[(delta.initial==initial)&(delta.P==p)&delta.intervention&(delta.muRatio==mr)].sort_values('alpha')
                    ax.errorbar(z.alpha,z.difference,yerr=1.96*z.se,fmt='o-',color=c,label=f'μ₁:μ₂={mr}:1',capsize=2)
                ax.axhline(0,color='black',ls='--');ax.set_title(f'P={p:.2f}');ax.set_xlabel('α');ax.set_ylabel('SPIR − SIR（人）');ax.grid(alpha=.2);ax.legend(fontsize=8)
            save(pdf,fig,f'SPIRとSIRの人数差：初期{initial}人')

        for initial in [2,100]:
            fig,axes=page(f'端点と介入OFFの比較：初期感染{initial}人',
                           '端点が通常SIRと一致するか、介入ON/OFFを同じ初期候補で比較。\n'
                           'λ₂=0でもI認識による隔離は残る。λ₁=0でも初期Pと発症待ちがあり、初期IのSIRとの同一性は自明ではない。')
            for ax,(alpha,mr) in zip(axes.flat,[(0,1),(0,3),(1,1),(1,3)]):
                for model,on,color,ls,label in [('SIR',True,'black','--','SIR ON'),('SIR',False,'#777777',':','SIR OFF'),
                        (f'SPIR_a{float(alpha)}_m{mr}',True,'#d55e00','-','端点 ON'),(f'SPIR_a{float(alpha)}_m{mr}',False,'#0072b2','-','端点 OFF')]:
                    z=summary[(summary.initial==initial)&(summary.model==model)&(summary.intervention==on)].sort_values('P')
                    ax.errorbar(z.P,z.meanR,yerr=1.96*z.se,label=label,color=color,ls=ls,marker='o',markersize=3,capsize=2)
                ax.set_title(f'{"λ₁=0" if alpha==0 else "λ₂=0"}、μ比{mr}:1');ax.set_xlabel('1辺感染確率 P');ax.set_ylabel('最終感染人数');ax.legend(fontsize=8);ax.grid(alpha=.2)
            save(pdf,fig,f'端点と介入OFF：初期{initial}人')

        fig,axes=page('graphごとの逆転の確認：初期2人、λ₁＝λ₂',
                       '3つのgraphを分けてSPIR−SIRを表示。1つのgraphの偶然だけで差が生じていないかを確認する。\n'
                       '各graph各条件100回。μ比1:1の小さい差と、μ比3:1の差を区別する。')
        for ax,(p,mr) in zip(axes.flat,[(.55,1),(.55,3),(.67,1),(.67,3)]):
            z=pairs[(pairs.initial==2)&(pairs.P==p)&pairs.intervention&(pairs.alpha==.5)&(pairs.muRatio==mr)].groupby('graph').difference.agg(['mean','std','size'])
            ax.errorbar(z.index,z['mean'],yerr=1.96*z['std']/np.sqrt(z['size']),fmt='o',capsize=4)
            ax.axhline(0,color='black',ls='--');ax.set_title(f'P={p:.2f}、μ比{mr}:1');ax.set_ylabel('SPIR − SIR（人）');ax.grid(alpha=.2)
        save(pdf,fig,'graphごとの人数差')

        fig,axes=page('別方式の直接Gillespieによる再確認',
                       '通常実装は感染候補の管理＋棄却法。別実装は毎回すべての候補を走査し、直接イベントを抽選する。\n'
                       '初期2人、λ₁=λ₂、μ比3:1。通常100回／graph、別実装200回／graph。誤差棒は試行差の95％区間。',1,2)
        for ax,p in zip(axes.flat,[.55,.67]):
            for offset,method,color in [(-.08,'optimized','#0072b2'),(.08,'direct','#d55e00')]:
                z=methods[(methods.P==p)&(methods.method==method)].sort_values('graph')
                ax.errorbar(np.arange(3)+offset,z.difference,yerr=1.96*z.se,fmt='o',capsize=4,color=color,label=method)
            ax.set_xticks(np.arange(3));ax.set_xticklabels(['ER4_0','ER4_1','ER4_2']);ax.axhline(0,color='black',ls='--');ax.set_title(f'P={p:.2f}');ax.set_ylabel('SPIR − SIR（人）');ax.legend();ax.grid(alpha=.2)
        save(pdf,fig,'独立実装による再確認')

        fig,axes=page('P状態の隔離が起きているか：初期2人',
                       '各試行で「P状態のときに新たに隔離された人数」を数えた。隔離した人も最後はRに含まれる。\n'
                       'この人数は、隔離によって何人の二次感染を防いだかを直接示すものではない。機構が作動した記録である。')
        for ax,p in zip(axes.flat,[.4,.55,.67,.8]):
            for mr,color in [(1,'#0072b2'),(3,'#d55e00')]:
                z=summary[(summary.initial==2)&(summary.P==p)&summary.intervention&(summary.alpha>=0)&(summary.muRatio==mr)].sort_values('alpha')
                ax.plot(z.alpha,z.meanQuarantinedP,'o-',label=f'μ比{mr}:1',color=color)
            ax.set_title(f'P={p:.2f}');ax.set_xlabel('α');ax.set_ylabel('Pのとき隔離された人数の平均');ax.legend(fontsize=8);ax.grid(alpha=.2)
        save(pdf,fig,'P状態の隔離の作動記録')

        fig,axes=page('平均の差を、広がる頻度と広がったときの人数に分ける',
                       '初期2人。便宜的に最終20人以上（全体の1％）を「広がった試行」と定義する。臨界点の定義ではない。\n'
                       '左は300試行中の該当割合、右は該当試行だけの平均人数。SPIRはλ₁=λ₂。条件付き人数の誤差棒は95％区間。')
        names=['SIR','SPIR μ比1:1','SPIR μ比3:1']
        for row,p in enumerate([.55,.67]):
            z=decomposition[(decomposition.initial==2)&(decomposition.P==p)&decomposition.intervention].set_index('model').loc[['SIR','SPIR_a0.5_m1','SPIR_a0.5_m3']]
            axes[row,0].bar(names,z.major_probability,color=['black','#0072b2','#d55e00'])
            axes[row,0].set_ylim(0,1);axes[row,0].set_title(f'P={p:.2f}：最終20人以上になる割合');axes[row,0].set_ylabel('試行の割合')
            axes[row,1].bar(names,z.conditional_mean,yerr=1.96*z.conditional_se,capsize=4,color=['black','#0072b2','#d55e00'])
            axes[row,1].set_title(f'P={p:.2f}：最終20人以上に限った平均');axes[row,1].set_ylabel('最終感染人数')
        save(pdf,fig,'広がる頻度と条件付き最終人数')

        focus=delta[(delta.initial==2)&delta.intervention&(delta.alpha==.5)&(delta.muRatio==3)&delta.P.isin([.55,.67])]
        fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.93,'今回言えること・まだ言えないこと',fontsize=20)
        lines=['初期2人（元の大規模実験と同じ0.1％）、λ₁=λ₂、μ₁:μ₂=3:1：']
        for row in focus.itertuples():
            lines.append(f'  P={row.P:.2f}：SPIR−SIR＝{row.difference:.2f}人、95％区間 [{row.lower95:.2f}, {row.upper95:.2f}]。')
        direct_negative=(methods[methods.method=='direct'].difference<0).sum()
        lines += ['',f'別実装の6 graph×P条件中、{direct_negative}/6でSPIRの平均感染人数がSIRより少なかった。',
                  '・λ₂=0は「Iが感染を広げない」であり、「Iの認識による隔離がない」ではない。',
                  '  4ノードの独立CTMCでも、λ₂=0の介入ONとOFFの期待値が異なった。',
                  '・λ₁=0にはP→Iの待ちがある。複数初期感染者の発症時刻も分散する。',
                  '  通常SIRの同時初期Iと完全に同じ実験ではない。',
                  '・同じPは、介入がない1辺の感染確率をそろえる条件。',
                  '  発症時刻、感染期間の分布、複数隣人への感染の相関までそろえる条件ではない。',
                  '・中間条件での逆転は小規模でも再現した。既存実装固有の問題だけでは説明しにくい。',
                  '  ただし、これだけで全コード・全設定の正しさや、一般的な大小関係を証明したわけではない。',
                  '・P隔離は実際に起きているが、逆転の原因への寄与はまだ分解できていない。',
                  '  次段階では「Pの隔離のみ無効」などのルール変更を別モデルとして比較できる。',
                  '・初期100人／2,000人は初期感染5％で、元の初期100人／100,000人とは異なる。',
                  '  小規模初期100人で同じ差が見えなくても、元の結果の否定にはならない。',
                  '', '生データ・全設定・乱数seed・初期ノード・source snapshot・予想は同じフォルダに保存。']
        fig.text(.07,.13,'\n'.join(lines),fontsize=11,linespacing=1.55)
        save(pdf,fig,'結論と限界')

    pages=int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={pdf_path}',f'-sPDFFile={pdf_path}',
                                      '-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())
    assert pages==len(index)
    pd.DataFrame(index).to_csv(OUT/'page_index.csv',index=False)
    verification=dict(completed_at=datetime.now().astimezone().isoformat(),production_runs=52800,
                      independent_direct_runs=2400,exact_ctmc_validation_runs=660000,direct_preflight_runs=80000,
                      raw_counts_checked=True,seed_eligibility_checked=True,matched_initial_nodes_checked=True,
                      rate_inversion_checked=True,source_snapshot_checked=True,pdf_pages=pages,
                      raw_sha256=sha(OUT/'raw.csv'),reference_raw_sha256=sha(OUT/'direct_reference.csv'),pdf_sha256=sha(pdf_path),
                      negative_reference_conditions=int(direct_negative),reference_total_conditions=6)
    verification['graph_sha256']={p.name:sha(p) for p in (OUT/'networks').glob('*.bin')}
    verification['observer_masks_sha256']={p.name:sha(p) for p in (OUT/'networks').glob('observers_*.csv')}
    verification['report_source_sha256']=sha(Path(__file__))
    (OUT/'verification.json').write_text(json.dumps(verification,ensure_ascii=False,indent=2)+'\n')
    (OUT/'README.md').write_text('# 両端・逆転の小規模検証\n\nPDF: endpoint_small_validation_ja.pdf\n\n'
        '予想とモデル: predictions.json。適応的追加検証: reference_predictions.json。\n'
        '主計算52,800試行、独立別実装2,400試行。4ノード検証660,000+80,000試行は主計算に含めない。\n'
        'raw.csv / direct_reference.csvに各試行を保存。summary.csv、summary_by_graph.csvに全条件を集計。\n'
        'paired_SPIR_minus_SIR.csv、paired_intervention_ON_minus_OFF.csv、independent_method_comparison.csvに差を保存。\n'
        '同じgraph内の統計区間とgraph間変動を区別。少数graph・有限サイズ・多重比較の限界あり。\n')
    print(json.dumps(verification,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
