"""Explain finite-size onset maps without equating colour changes with criticality."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/phase_plane_sir_spir_20261104'
GRAPHS=['ER4','SF4','ER8','SF8']
POLICIES=['QUARANTINE','HALF_QUARANTINE','ADVICE']
NAMES={'QUARANTINE':'モデル1：全隣人隔離','HALF_QUARANTINE':'モデル2：50％隔離','ADVICE':'モデル3：累積忠告'}


def edges(x,lo,hi):
    x=np.asarray(sorted(x));return np.r_[max(lo,x[0]-(x[1]-x[0])/2),(x[:-1]+x[1:])/2,min(hi,x[-1]+(x[-1]-x[-2])/2)]


def heat(ax,q,metric,title,cmap='viridis',vmin=0,vmax=1):
    a=q.pivot(index='phi',columns='P',values=metric).sort_index().sort_index(axis=1)
    mesh=ax.pcolormesh(edges(a.columns,0,1),edges(a.index,0,.95),a.to_numpy(),cmap=cmap,vmin=vmin,vmax=vmax,shading='flat',rasterized=True)
    ax.set(title=title,xlabel='P（無介入の1辺感染確率）',ylabel='φ（observer割合）',xlim=(0,1),ylim=(0,.95))
    return mesh


def report(stage,d,final=False):
    import phase_plane_study as study
    plt.rcParams.update({'font.family':FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf').get_name(),
                         'font.size':9,'axes.unicode_minus':False,'pdf.fonttype':42})
    target=OUT/('P_phi_SIR_SPIR_report_ja.pdf' if final else f'{stage}_phase_plane_ja.pdf')
    index=[];preview=OUT/f'{stage}_previews';preview.mkdir(exist_ok=True)
    ratios=sorted(set(zip(d.loc[d.model=='SPIR','lambdaRatio'],d.loc[d.model=='SPIR','muRatio'])))
    n=int(d.N.iloc[0]);initial=int(d.initial.iloc[0]);graphs=int(d.graphs.iloc[0]);runs=int(d.runs.iloc[0])
    with PdfPages(target) as pdf:
        def finish(fig,title,save=False):
            page=len(index)+1
            fig.text(.04,.02,f'{"最終報告" if final else "完了した段階のみの報告"} ／ {stage} ／ {page}',fontsize=8)
            pdf.savefig(fig)
            if save or page<=2:fig.savefig(preview/f'page_{page:03d}.png',dpi=110)
            plt.close(fig);index.append(dict(page=page,title=title))
        def textpage(title,paragraphs):
            fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,title,fontsize=19,va='top');y=.84
            for t in paragraphs:
                fig.text(.06,y,t,fontsize=11,va='top',linespacing=1.7)
                y-=.038*(t.count('\n')+1)+.04
            finish(fig,title)
        textpage('教授の問い：境界が動くのか、感染規模が変わるのか',[
            '横軸P、縦軸φ、色は最終感染者割合R∞。SIRとSPIRを同じ色の尺度で比較する。\n境界の位置と、境界を越えた後の色の濃さは別の問い。',
            f'この段階の実測：N={n:,}、初期{initial}人、独立graph {graphs}個／種類、各セル計{runs}試行。\nER/SF、平均次数4/8、3介入。'+('全6率比。' if len(ratios)>1 else 'まずλ比・μ比とも1:1のスモールスタート。'),
            '平均R∞に加え、大流行確率Pr(R∞≥5%)と、大流行時の平均規模を分けて表示。\n平均の差が、流行の発生確率の差なのか、発生後の規模の差なのかを見分ける。',
            '色の境目を、そのまま無限サイズの転移点とは呼ばない。\n平均R∞=1%／大流行確率10%は、ここで明示した有限サイズの操作的な指標。',
            ('後半で境界の追加計算・N/初期人数/隔離規則の感度と不確かさを確認する。' if final else
             'このPDFは完了・検証した段階の結果だけ。後続の本計算や無限サイズの結論ではない。')])
        textpage('モデル・計算前の予想・検証の順序',[
            'SIR：S→I→R。SPIR：S→P→I→R、PもIも感染性あり。Pはobserverから不可視。\n初期は非observerから重複なし一様選択し、SIRはI、SPIRはPへ同時に配置。',
            '隣人Iの検知では、そのIも介入対象。observer自己発症でも発動。自身は必ず隔離。\nモデル1は全隣人隔離、モデル2は各隣人を独立50％隔離、モデル3は忠告ごと受け手の感染率を半減。',
            '隔離は健康状態と別。隔離P/Iも進行してR∞へ入る。隔離・回復後も監視と再発動を継続。\nSIR μ=1、SPIR μ₁+μ₂=2。率比を保ち、同じ無介入Pになるようλを逆算。',
            '予想は計算前に保存。SIR/SPIRの大小や、φに対する単調性は結果へ強制しない。\n厳密4node CTMC→graph監査→別枠smoke→予備走査→全件検証→次段階の順。',
            'P=0の人数、感染会計、初期observer除外、感染率換算、巨大成分上限を全試行で照合。\n感染observer割合の分母は全observer。φ=0は未定義。感染observerの条件付き分類は今回は扱わない。'])
        a=pd.read_csv(OUT/'network_audit.csv');a=a[a.N==n]
        fig,ax=plt.subplots(figsize=(11.7,8.3));ax.axis('off')
        fig.text(.05,.94,f'感染計算前のネットワーク監査：N={n:,}',fontsize=17)
        tab=a[['graph','replica','meanDegree','giantFraction','maxDegree','clustering','degreeAdjustments']].copy()
        tab=tab.round(5)
        ax.table(cellText=tab.astype(str).values,colLabels=['graph','独立番号','平均次数','LCC/N','最大次数','C','次数和調整'],loc='center',cellLoc='center',bbox=[.04,.15,.92,.65])
        fig.text(.05,.14,'単純性・次数和・別BFSのLCC・保存graphのhashを確認。SFは指数3目標、上限floor(√N)。\nSFのcutoff・次数和調整もNで変わるため、Nだけを変えた純粋な因果比較とは解釈しない。',fontsize=10)
        finish(fig,'ネットワーク監査')
        for g in GRAPHS:
            for policy in POLICIES:
                q=d[(d.graph==g)&((d.policy==policy)|(d.phi==0))].copy()
                models=[('SIR',1,1)]+[('SPIR',l,m) for l,m in ratios]
                for metric,label in [('meanRinf','平均最終感染者割合'),('major5','大流行確率：R∞≥5%'),('conditionalR5','大流行時だけの平均R∞')]:
                    fig,axs=plt.subplots(2,4 if len(models)>2 else 2,figsize=(11.7,8.3),squeeze=False)
                    fig.subplots_adjust(top=.78,bottom=.12,wspace=.38,hspace=.40,right=.90)
                    title=f'{g} ／ {NAMES[policy]} ／ {label}'
                    fig.text(.04,.95,title,fontsize=16,va='top')
                    fig.text(.04,.88,'同じ色の尺度0〜1。P・φの実測セルを着色し、追加の補間値は生成しない。\n白いセルは条件付き平均の該当流行0回で未定義。境界付近は反復数・Nで変動する。',fontsize=10,va='top')
                    for ax,(model,l,m) in zip(axs.flat,models):
                        z=q[(q.model==model)&(q.lambdaRatio==l)&(q.muRatio==m)]
                        im=heat(ax,z,metric,'SIR' if model=='SIR' else f'SPIR λ比{l}:1 μ比{m}:1')
                    for ax in list(axs.flat)[len(models):]:ax.axis('off')
                    cax=fig.add_axes([.93,.2,.015,.5]);fig.colorbar(im,cax=cax)
                    finish(fig,title,save=(g=='ER4' and policy=='QUARANTINE' and metric=='meanRinf'))
                for metric,label in [('meanRinf','平均R∞の差'),('major5','大流行確率の差')]:
                    sir=q[q.model=='SIR'][['phi','P',metric]].rename(columns={metric:'sir'})
                    fig,axs=plt.subplots(2,3 if len(ratios)>1 else 1,figsize=(11.7,8.3),squeeze=False)
                    fig.subplots_adjust(top=.78,bottom=.12,wspace=.35,hspace=.4,right=.90)
                    title=f'{g} ／ {NAMES[policy]} ／ SPIR−SIR：{label}'
                    fig.text(.04,.95,title,fontsize=15,va='top')
                    fig.text(.04,.88,'赤：SPIRの方が大きい。青：SPIRの方が小さい。全図の色は−1〜1で共通。\n点推定の差。色だけで有意差と判断しない。条件付き大流行規模の比較とは別。',fontsize=10,va='top')
                    for ax,(l,m) in zip(axs.flat,ratios):
                        z=q[(q.model=='SPIR')&(q.lambdaRatio==l)&(q.muRatio==m)].merge(sir,on=['phi','P'])
                        z['difference']=z[metric]-z.sir
                        im=heat(ax,z,'difference',f'λ比{l}:1 μ比{m}:1','RdBu_r',-1,1)
                    for ax in list(axs.flat)[len(ratios):]:ax.axis('off')
                    fig.colorbar(im,cax=fig.add_axes([.93,.2,.015,.5]))
                    finish(fig,title)
                fig,axs=plt.subplots(1,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.77,bottom=.14,wspace=.25)
                title=f'{g} ／ {NAMES[policy]} ／ 境界線の比較'
                fig.text(.04,.95,title,fontsize=16,va='top')
                fig.text(.04,.88,'左：平均R∞=1%。右：Pr(R∞≥5%)=10%。各φで最初の上向きcrossingを採用。\n線の位置は隣接した実測点間の線形補間。実測点や厳密な臨界点とは区別する。未到達は空白。',fontsize=10,va='top')
                for ax,(metric,level) in zip(axs,[('meanRinf',.01),('major5',.1)]):
                    for model,l,m in models:
                        coords=[]
                        for phi,z in q[(q.model==model)&(q.lambdaRatio==l)&(q.muRatio==m)].groupby('phi'):
                            z=z.sort_values('P');value,*_=study.crossing(z.P,z[metric],level);coords.append((value,phi))
                        xy=np.array(coords);ax.plot(xy[:,0],xy[:,1],label='SIR' if model=='SIR' else f'SPIR {l}:1/{m}:1',color='black' if model=='SIR' else None,lw=2 if model=='SIR' else 1,marker='o',ms=3)
                    ax.set(xlabel='Pの操作的な立ち上がり',ylabel='φ',xlim=(0,1),ylim=(0,.95),title=metric);ax.grid(alpha=.2);ax.legend(fontsize=7)
                finish(fig,title)
        if final:
            supplemental(pdf,finish,textpage,study)
        else:
            textpage('この段階から言えること／まだ言えないこと',[
                '全セルは実計算。smokeや厳密照合の試行を本結果の平均へ混ぜていない。\n平均の色・大流行確率・条件付き規模を見比べ、変化がどこから来るかを区別する。',
                '粗いP・φ格子で見える境界は有限サイズの目安。これだけで転移点移動とは結論しない。\n境界の実測細分化、独立graph、N、初期人数を変えた確認が次段階。',
                'φの増加では同じランダム順のobserver集合を包含させる。初期感染者は各φで非observerから選ぶ。\n図のセルの独立性を仮定した同時検定や、全条件の順位に関する定理は主張しない。'])
    pd.DataFrame(index).to_csv(OUT/f'{stage}_{"final" if final else "stage"}_page_index.csv',index=False)
    assert study.pdf_count(target)==len(index)
    study.write(target.stem+'_metadata.json',dict(pdf=str(target),pages=len(index),sha256=study.sha(target),stage=stage,final=final))
    return target


def supplemental(pdf,finish,textpage,study):
    textpage('境界を細かく測る：何を転移点と呼ばないか',[
        'ここからはモデル1・λ比/μ比とも1:1・φ=.1/.3/.5/.7/.9を重点確認。\n全率比と全3介入の色図は前半。サイズ精査を全率比へ拡張したわけではない。',
        'N2000、独立3graph、各150試行で、SIR/SPIR両方の粗い境界をP=.01刻みに細分化。\n粗い走査のmean1%と大流行確率10%の両方のbracketを採用し、前後.02も測る。',
        'さらにN1000/2000/8000、初期1人と人口比0.1%を確認。各80試行／graph。\n同じseedを再現した分は独立標本として足さず、段階別に表示する。',
        '境界の位置の不確かさは、固定graph内の試行変動とgraph間の変動を区別する。\n3graphではアンサンブル推定は粗い。真の無限サイズ臨界点の証明にはしない。'])
    refine=pd.read_csv(OUT/'refine_aggregate.csv');sizes=pd.read_csv(OUT/'sizes_aggregate.csv');rules=pd.read_csv(OUT/'rules_aggregate.csv')
    density=pd.read_csv(OUT/'density_aggregate.csv');full=pd.read_csv(OUT/'maps_aggregate.csv')
    for g in GRAPHS:
        fig,axs=plt.subplots(2,3,figsize=(11.7,8.3));fig.subplots_adjust(top=.78,bottom=.12,wspace=.3,hspace=.35)
        title=f'{g} ／ 境界付近：独立graphの不確かさ'
        fig.text(.04,.95,title,fontsize=16,va='top')
        fig.text(.04,.88,'N2000・初期1人・モデル1・率比1:1/1:1。各150回×3graph。\n帯は3graph平均に対するt近似95%区間（df=2）。点ごとの区間で、同時保証ではない。細分化範囲の点を表示。',fontsize=10,va='top')
        for ax,phi in zip(axs.flat,[.1,.3,.5,.7,.9]):
            for model,color in [('SIR','black'),('SPIR','#0072b2')]:
                q=refine[(refine.graph==g)&np.isclose(refine.phi,phi)&(refine.model==model)&(refine.P>0)&(refine.P<.99)].sort_values('P')
                # Preserve gaps: scatter measured points; don't visually fill unmeasured intervals.
                ax.errorbar(q.P,q.meanRinf,yerr=[q.meanRinf-q.meanRinfLower,q.meanRinfUpper-q.meanRinf],fmt='o',ms=3,color=color,label=model,alpha=.8)
            ax.axhline(.01,color='gray',ls=':');ax.set(title=f'φ={phi:g}',xlabel='P',ylabel='平均R∞');ax.grid(alpha=.2);ax.legend(fontsize=8)
        axs.flat[-1].axis('off');finish(fig,title,save=(g=='ER4'))
        for seedmode in ['one','density']:
            fig,axs=plt.subplots(1,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.77,bottom=.14,wspace=.25)
            title=f'{g} ／ サイズ確認 ／ '+('初期1人' if seedmode=='one' else '初期人口比0.1%')
            fig.text(.04,.95,title,fontsize=16,va='top')
            fig.text(.04,.88,'モデル1・率比1:1/1:1。N1000/2000/8000、3graph×各80回。粗い推定から事前規則で選んだPを測定。\n点間の線は境界の補間。bracket幅が広い箇所や未到達は、閾値の位置が未解像／未確定。',fontsize=10,va='top')
            for ax,(metric,level) in zip(axs,[('meanRinf',.01),('major5',.1)]):
                for n,color in [(1000,'#009e73'),(2000,'#0072b2'),(8000,'#d55e00')]:
                    initial=1 if seedmode=='one' else round(n*.001)
                    for model in ['SIR','SPIR']:
                        xy=[]
                        sub=sizes[(sizes.graph==g)&(sizes.N==n)&(sizes.initial==initial)&(sizes.model==model)]
                        for phi,q in sub.groupby('phi'):
                            q=q.sort_values('P');value,lo,hi,_=study.crossing(q.P,q[metric],level);xy.append((value,phi,lo,hi))
                        a=np.array(xy);ax.plot(a[:,0],a[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',ms=3,label=f'N{n} {model}')
                        finite=np.isfinite(a[:,0]);ax.hlines(a[finite,1],a[finite,2],a[finite,3],color=color,alpha=.35)
                ax.set(xlabel='操作的な境界P',ylabel='φ',title=metric,xlim=(0,1),ylim=(0,.95));ax.grid(alpha=.2);ax.legend(fontsize=7)
            finish(fig,title)
        fig,axs=plt.subplots(1,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.77,bottom=.14,wspace=.25)
        title=f'{g} ／ 検知の引き金Iを隔離に含める影響'
        fig.text(.04,.95,title,fontsize=16,va='top')
        fig.text(.04,.88,'N2000・初期1人・モデル1・率比1:1/1:1。同じgraph・observer・初期node・seed。\n現在は引き金Iも隔離。旧規則は引き金Iを除外。自己発症時の介入と監視継続は共通。',fontsize=10,va='top')
        for ax,(metric,level) in zip(axs,[('meanRinf',.01),('major5',.1)]):
            for rule,color in [('include','#0072b2'),('exclude','#d55e00')]:
                for model in ['SIR','SPIR']:
                    xy=[]
                    for phi,q in rules[(rules.graph==g)&(rules.rule==rule)&(rules.model==model)].groupby('phi'):
                        q=q.sort_values('P');value,*_=study.crossing(q.P,q[metric],level);xy.append((value,phi))
                    a=np.array(xy);ax.plot(a[:,0],a[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',label=f'{rule} {model}')
            ax.set(xlabel='操作的な境界P',ylabel='φ',title=metric,xlim=(0,1),ylim=(0,.95));ax.legend(fontsize=8);ax.grid(alpha=.2)
        finish(fig,title)
        fig,axs=plt.subplots(1,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.77,bottom=.14,wspace=.25)
        title=f'{g} ／ 初期人数による境界の変化'
        fig.text(.04,.95,title,fontsize=16,va='top')
        fig.text(.04,.88,'同じN2000のP–φ全体走査。モデル1・率比1:1/1:1、初期1人と2人（人口比0.1%）。\n種を増やすと初期消滅の確率も変わる。初期条件への依存と、感染過程の境界を分けて解釈。',fontsize=10,va='top')
        for ax,(metric,level) in zip(axs,[('meanRinf',.01),('major5',.1)]):
            for init,dat,color in [(1,full,'#0072b2'),(2,density,'#d55e00')]:
                for model in ['SIR','SPIR']:
                    xy=[]
                    sub=dat[(dat.graph==g)&((dat.policy=='QUARANTINE')|(dat.phi==0))&(dat.model==model)&(dat.lambdaRatio==1)&(dat.muRatio==1)]
                    for phi,q in sub.groupby('phi'):
                        q=q.sort_values('P');value,*_=study.crossing(q.P,q[metric],level);xy.append((value,phi))
                    a=np.array(xy);ax.plot(a[:,0],a[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',label=f'初期{init} {model}')
            ax.set(xlabel='操作的な境界P',ylabel='φ',title=metric,xlim=(0,1),ylim=(0,.95));ax.legend(fontsize=8);ax.grid(alpha=.2)
        finish(fig,title)
    make_findings(refine,full,study)
    bootstrap=bootstrap_onsets(study)
    for definition,sub in bootstrap.groupby('definition'):
        fig,ax=plt.subplots(figsize=(11.7,8.3));ax.axis('off')
        title='境界差の不確かさ：'+definition
        fig.text(.04,.95,title,fontsize=17,va='top')
        fig.text(.04,.88,'N2000・初期1人・モデル1・率比1:1/1:1。Δ=SPIR境界−SIR境界。\n独立graphと各graph内の試行を再標本化するpaired階層bootstrap 300回。両方の交差が全再標本で存在した場合だけ区間を表示。\n3graphによる探索的な点ごとの区間。真の臨界点・全条件同時の保証ではない。',fontsize=9,va='top')
        tab=[]
        for r in sub.itertuples():
            tab.append([r.graph,f'{r.phi:.1f}',f'{r.delta:.4f}' if np.isfinite(r.delta) else '未到達',
                        f'[{r.lower95:.4f}, {r.upper95:.4f}]' if np.isfinite(r.lower95) else '打切りあり／未確定',
                        f'{r.jointCrossingFraction:.3f}',r.evidence])
        ax.table(cellText=tab,colLabels=['graph','φ','Δ点推定','bootstrap95%区間','両交差割合','判定'],bbox=[.02,.08,.96,.66],cellLoc='center')
        finish(fig,title)
    textpage('結果の整理：測定で答えたことと残る限界',[
        '平均R∞、流行確率、条件付き規模、SPIR−SIRの地図を同じ条件で比較した。\n立ち上がりはmean1%と大流行確率10%を併記し、他の定義もCSVに保存。',
        '全セルの単位は実測値。線形補間した境界はCSVでbracketと区別。\nサイズ確認でbracketが広い場合、そこは解像度不足として残す。未到達を0や1へ置換しない。',
        '独立graphは3個で、サイズ確認は最大8000node。\n統計的な再現性と無限サイズの臨界点の証明は別。全率比・全モデルの無限サイズ結論は出さない。',
        'matched Pは無介入の1辺感染確率をそろえる操作。感染期間分布や検知タイミングは一致しない。\n隔離規則を変えた旧版と新版の境界も別過程として表示した。',
        '数値の要点はmeasured_findings.csvと各段階のboundaries.csv、全条件と回数はVERIFIED.json。\n同seedの再計測を独立標本として加算せず、予想に反する結果も保存する。'])


def make_findings(refine,full,study):
    rows=[]
    b=pd.read_csv(OUT/'refine_boundaries.csv')
    keys=['N','graph','phi','policy','lambdaRatio','muRatio','initial','rule','definition']
    s=b[b.model=='SIR'];p=b[b.model=='SPIR']
    paired=p.merge(s,on=keys,suffixes=('_SPIR','_SIR'))
    paired['difference']=paired.estimate_SPIR-paired.estimate_SIR
    paired['brackets_separated']=(paired.bracketHigh_SPIR<paired.bracketLow_SIR)|(paired.bracketHigh_SIR<paired.bracketLow_SPIR)
    paired['interpretation']='finite-size operational crossing; bracket separation is not a significance test'
    paired.to_csv(OUT/'measured_findings.csv',index=False)
    # Three-graph paired pointwise intervals for differences in mean and outbreak probability.
    d=pd.read_csv(OUT/'maps_by_graph.csv');keys=['N','graph','replica','phi','P','policy','initial','rule']
    s=d[d.model=='SIR'][keys+['meanRinf','major5']]
    q=d[d.model=='SPIR'].merge(s,on=keys,suffixes=('','_SIR'))
    q['differenceMean']=q.meanRinf-q.meanRinf_SIR;q['differenceProbability']=q.major5-q.major5_SIR
    grouping=[k for k in keys if k!='replica']+['lambdaRatio','muRatio']
    for key,z in q.groupby(grouping):
        row=dict(zip(grouping,key))
        for metric in ['differenceMean','differenceProbability']:
            v=z[metric].to_numpy();half=4.303*v.std(ddof=1)/np.sqrt(3)
            row[metric]=v.mean();row[metric+'Lower']=v.mean()-half;row[metric+'Upper']=v.mean()+half
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/'paired_pointwise_differences.csv',index=False)


def bootstrap_onsets(study):
    """Paired graph/run resampling, retaining censored first crossings explicitly."""
    target=OUT/'refined_onset_bootstrap.csv'
    if target.exists():return pd.read_csv(target)
    summary=pd.read_csv(OUT/'refine_summary.csv');rng=np.random.default_rng(2026110411);rows=[];B=300
    def first_cross(ps,ys,level):
        return np.array([study.crossing(ps,y,level)[0] for y in ys])
    for g in GRAPHS:
        for phi in [.1,.3,.5,.7,.9]:
            sub=summary[(summary.graph==g)&np.isclose(summary.phi,phi)]
            ps=np.sort(sub.P.unique());values=np.empty((2,3,len(ps),150))
            for mi,model in enumerate(['SIR','SPIR']):
                for j in range(3):
                    for pi,p in enumerate(ps):
                        row=sub[(sub.model==model)&(sub.replica==j)&np.isclose(sub.P,p)].iloc[0]
                        r=pd.read_csv(OUT/f'refine_raw/{row.id}.csv.gz')
                        values[mi,j,pi]=r.recovered.to_numpy()/2000
            graph_draw=rng.integers(0,3,(B,3));means=np.empty((2,B,len(ps)));probs=np.empty_like(means)
            for pi in range(len(ps)):
                # Same graph and epidemic-run index draws for SIR and SPIR.
                run_draw=rng.integers(0,150,(B,3,150))
                for mi in range(2):
                    samples=values[mi,:,pi,:][graph_draw[:,:,None],run_draw]
                    means[mi,:,pi]=samples.mean(axis=(1,2));probs[mi,:,pi]=(samples>=.05).mean(axis=(1,2))
            for definition,curves,level in [('mean1%',means,.01),('Pr(size5%)=10%',probs,.1)]:
                a=first_cross(ps,curves[0],level);b=first_cross(ps,curves[1],level)
                finite=np.isfinite(a)&np.isfinite(b)
                base=values.mean(axis=(1,3)) if definition=='mean1%' else (values>=.05).mean(axis=(1,3))
                av=study.crossing(ps,base[0],level)[0];bv=study.crossing(ps,base[1],level)[0]
                delta=bv-av
                lo,hi=np.quantile(b-a,[.025,.975]) if finite.all() else (np.nan,np.nan)
                evidence='未確定'
                if np.isfinite(lo):
                    evidence='SPIR境界が低い' if hi<0 else ('SPIR境界が高い' if lo>0 else '0を含む')
                rows.append(dict(graph=g,phi=phi,definition=definition,delta=delta,lower95=lo,upper95=hi,
                      jointCrossingFraction=finite.mean(),sirNoCrossingFraction=np.mean(~np.isfinite(a)),spirNoCrossingFraction=np.mean(~np.isfinite(b)),
                      bootstrapReplicates=B,evidence=evidence,interpretation='pointwise finite-size operational boundary, 3 graph exploratory bootstrap'))
    result=pd.DataFrame(rows);result.to_csv(target,index=False);return result
