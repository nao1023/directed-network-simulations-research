"""Audited 2026-10-29 ER/configuration-SF study; all plots have preceding explanations."""
import argparse
import hashlib
import json
import shutil
import struct
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/comprehensive_sir_spir_20261029'
GRAPHS=['ER4','SF4','ER8','SF8']
POLICIES=['QUARANTINE','HALF_QUARANTINE','ADVICE']
PHIS=[.1,.3,.5]
PS=np.r_[np.arange(20)/20,.99]
NAMES={'NONE':'observerなし','QUARANTINE':'モデル1：隣人を必ず隔離','HALF_QUARANTINE':'モデル2：隣人を50%で隔離','ADVICE':'モデル3：忠告のたび感染を受ける率を半減'}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(name,data):(OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
def now():return datetime.now().astimezone().isoformat()


def prepare():
    if list((OUT/'points_r100').glob('*.csv.gz')):raise RuntimeError('Predictions must precede production.')
    audit=pd.read_csv(OUT/'network_audit.csv').set_index('graph');hashes={}
    hist=[]
    for name in GRAPHS:
        path=OUT/f'networks/{name}.bin';hashes[name]=sha(path)
        with path.open('rb') as f:
            n,m=struct.unpack('>ii',f.read(8));edges=np.frombuffer(f.read(),dtype='>i4').reshape(-1,2)
        assert n==100000 and m==len(edges) and (edges[:,0]<edges[:,1]).all()
        assert edges.min()>=0 and edges.max()<n and len(np.unique(edges[:,0].astype('int64')*n+edges[:,1]))==m
        degree=np.bincount(edges.ravel(),minlength=n)
        assert abs(degree.mean()-int(name[-1]))<.05
        if name.startswith('SF'):assert degree.mean()==int(name[-1])
        # Independent BFS, separate from the Java preflight implementation.
        sources=np.r_[edges[:,0],edges[:,1]];targets=np.r_[edges[:,1],edges[:,0]]
        offsets=np.r_[0,np.bincount(sources,minlength=n).cumsum()];neighbors=targets[np.argsort(sources,kind='stable')]
        labels=np.full(n,-1,dtype='int32');sizes=[]
        for seed in range(n):
            if labels[seed]>=0:continue
            index=len(sizes);queue=[seed];labels[seed]=index
            for u in queue:
                for v in neighbors[offsets[u]:offsets[u+1]]:
                    if labels[v]<0:labels[v]=index;queue.append(int(v))
            sizes.append(len(queue))
        assert max(sizes)==audit.loc[name,'giantSize'] and len(sizes)==audit.loc[name,'components']
        np.savez_compressed(OUT/f'components_{name}.npz',labels=labels,sizes=np.array(sizes),degree=degree)
        values,counts=np.unique(degree,return_counts=True)
        hist.extend(dict(graph=name,degree=int(k),count=int(c),fraction=float(c/n)) for k,c in zip(values,counts))
        print(f'INDEPENDENT PREFLIGHT {name}: mean={degree.mean():.6f}, GCC={max(sizes)/n:.6f}',flush=True)
    pd.DataFrame(hist).to_csv(OUT/'degree_distribution.csv',index=False)
    save('network_sha256.json',hashes)
    rows=[]
    for graph in GRAPHS:
        for phi,policy in [(0,'NONE')]+[(f,p) for p in POLICIES for f in PHIS]:
            for model,lr,mr in [('SIR',1,1)]+[('SPIR',l,m) for l in [1,2] for m in [1,2,3]]:
                for p in PS:
                    id=f'{graph}_f{phi:.1f}_{policy}_{model}_l{lr}_m{mr}_P{p:.4f}'.replace('.','p')
                    rows.append(dict(graph=graph,phi=phi,policy=policy,model=model,lambdaRatio=lr,muRatio=mr,P=p,id=id))
    plan=pd.DataFrame(rows);plan.to_csv(OUT/'plan_all.csv',index=False)
    plan[plan.policy.eq('NONE')].to_csv(OUT/'plan_baseline.csv',index=False)
    plan[~plan.policy.eq('NONE')].to_csv(OUT/'plan_observers.csv',index=False)
    smoke=plan[plan.P.isin([0,.5,.99])]
    smoke.to_csv(OUT/'plan_smoke.csv',index=False)
    save('experiment.json',dict(N=100000,initial=100,runs=100,graphs=GRAPHS,phis=[0]+PHIS,policies=NAMES,
        P=PS.tolist(),lambdaRatios=[1,2],muRatios=[1,2,3],muNormalization='mu1+mu2=2; SIR mu=1',
        sf='random stub pairing, local degree-preserving repair, 20E attempted neutral edge switches; approximate simple configuration ensemble',
        sfDegrees='capped continuous exponent-3 Pareto, minimum kmean/2, cutoff floor(sqrt(N)), unbiased integer rounding; random +/-1 adjustments to exact degree sum',
        intervention='Each newly adjacent I and self onset triggers; self always quarantined; neighbor I trigger exempt; own onset has no exempt neighbor.',
        advice='Every received advice multiplies recipient susceptibility by 1/2; factors multiply across sources and repeated triggers.',
        surveillance='Fixed graph monitoring continues after quarantine/recovery; quarantined P/I progress but do not transmit.',
        initialPolicy='100 uniformly selected distinct NON-observers, simultaneous; SIR I, SPIR P',
        average='all trials incl extinction; initial cases included in Rinf',conditions=len(plan),epidemicRuns=len(plan)*100))
    save('predictions.json',dict(recorded_at=now(),invariants=['Zero infection gives exactly 100 cases.','All SIR observers remain uninfected.',
        'Quarantine does not change S/P/I/R health state. No quarantined source or recipient can transmit/be infected.',
        'All six rate pairs recover requested unmitigated edge P. All case counts = 100+transmissions.'],
        hypotheses=['Without observers, increasing initial seeds largely removes extinction effects, so equal-P final-size curves should be close; finite-size effects remain.',
        'SF can support spread at lower P than ER at the same mean; mean degree 8 generally spreads more than 4.',
        'Full quarantine generally suppresses more than 50% quarantine; advice is not assigned an a priori fixed ranking.',
        'Differences across SPIR ratios become more visible with observers, since infection timing relative to recognition changes.',
        'SIR immediate recognition protects observers; SPIR P-stage infection allows infected observers including self-onset triggers.'],
        onset='No numerical infinite-N threshold or refined numerical onset is claimed; primary plots use all measured P values.'))
    (OUT/'CODE_AUDIT.md').write_text('''# Pre-production audit\n\nThe new simulator keeps S/P/I/R separate from quarantine and warning count. It uses exact rejection thinning: proposal rate max(lambda1,lambda2) times active infectious-to-susceptible arcs, acceptance = source stage rate/max times 2^(-recipient advice count). Rejected proposals advance time without a state event. Onset and recovery clocks run for quarantined cases. I recognition is deterministic and immediate after each new I event, including observer self onset, before the next stochastic event. All simultaneous initial states are installed first. Each new recognition is a separate event; repeat warnings multiply, and 50% neighbor decisions are independent on each event. Own quarantine is certain, neighbor I trigger is excluded, self onset has no exempt neighbor. Monitoring persists on the fixed graph.\n\nTests cover all six rate inversions, exact one-edge probabilities for unequal stage rates, no-infection/multiple seeds, S health state under quarantine, self-onset detection and repeated warnings, simulator reuse, simple configuration degree invariants/reproducibility and an independent exhaustive four-node CTMC. The independent CTMC explicitly enumerates all half-quarantine outcomes and recipient warning factors without using dynamic arc bookkeeping or rejection thinning. The experiment preserves source, graph and raw seed provenance. SF stub pairing is repaired to a simple graph and then mixed using neutral degree-preserving swaps. This finite mixing does not establish mathematically exact independent uniform samples from all simple graphs.\n''')
    paths=list((ROOT/'app/src/main/java/observermodel/comparison').glob('*.java'))
    paths+=list((ROOT/'app/src/test/java/observermodel/comparison').glob('*.java'))
    paths += [ROOT/'app/src/main/java/observermodel/spir/network/CompactGraph.java',ROOT/'app/src/main/java/observermodel/spir/network/LargeERGenerator.java',
              ROOT/'app/src/main/java/observermodel/spir/ObserverSampler.java',ROOT/'app/src/main/java/observermodel/experiment/SeedDerivation.java',Path(__file__).resolve()]
    manifest={}
    for path in paths:
        rel=path.relative_to(ROOT);target=OUT/'source_snapshot'/rel;target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(path,target);manifest[str(rel)]=sha(path)
    (OUT/'source_snapshot/manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    save('RUN_STATUS.json',dict(stage='prepared',conditions=len(plan),runs_per_point=100))
    print(f'{len(plan)} conditions x 100 runs; smoke {len(smoke)} x 3 runs',flush=True)


def all_results(runs):
    paths=list(OUT.glob(f'summary_plan_*_r{runs}.csv'))
    if runs==100:paths=[p for p in paths if 'smoke' not in p.name]
    return pd.concat([pd.read_csv(p) for p in paths],ignore_index=True).drop_duplicates('id',keep='last')


def verify(smoke=False):
    runs=3 if smoke else 100;d=all_results(runs)
    plan=pd.read_csv(OUT/('plan_smoke.csv' if smoke else 'plan_all.csv'))
    assert len(d)==len(plan) and set(d.id)==set(plan.id)
    assert d.N.eq(100000).all() and d.initial.eq(100).all() and d.runs.eq(runs).all()
    hashes=json.loads((OUT/'network_sha256.json').read_text())
    for name,h in hashes.items():assert sha(OUT/f'networks/{name}.bin')==h
    for name,h in json.loads((OUT/'source_snapshot/manifest.json').read_text()).items():assert sha(ROOT/name)==h,name
    components={g:np.load(OUT/f'components_{g}.npz') for g in GRAPHS}
    seed_cache={};observer_mean=[]
    for index,row in enumerate(d.itertuples()):
        raw=pd.read_csv(OUT/f'points_r{runs}/{row.id}.csv.gz');assert len(raw)==runs and np.array_equal(raw.run,np.arange(runs))
        assert raw.randomSeed.nunique()==runs and (raw.recovered==100+raw.transmissions).all()
        assert raw.recovered.between(100,100000).all() and raw.peak.between(100,100000).all()
        values=raw.recovered.to_numpy()/100000;sd=values.std(ddof=1);half=1.96*sd/np.sqrt(runs)
        assert abs(values.mean()-row.meanRinf)<1e-12 and abs(sd-row.sdRinf)<1e-12
        assert abs(max(0,values.mean()-half)-row.ci95Lower)<1e-12 and abs(min(1,values.mean()+half)-row.ci95Upper)<1e-12
        if row.P==0:assert raw.recovered.eq(100).all()
        if row.model=='SIR':assert raw.infectedObservers.eq(0).all()
        if row.phi==0:
            assert np.isnan(row.infectedObserverFraction) and raw[['detections','selfDetections','infectedObservers','activated','warned','quarantined']].eq(0).all().all()
        else:
            assert abs(raw.infectedObservers.mean()/(row.phi*100000)-row.infectedObserverFraction)<1e-12
            assert (raw.infectedObservers<=row.phi*100000).all()
        if row.model=='SPIR':
            assert abs(row.lambda1/row.lambda2-row.lambdaRatio)<1e-9 if row.P>0 else row.lambda1==row.lambda2==0
            assert abs(row.mu1/row.mu2-row.muRatio)<1e-9
            p=1-row.mu1/(row.mu1+row.lambda1)*row.mu2/(row.mu2+row.lambda2)
        else:p=row.lambda2/(row.lambda2+1)
        assert abs(p-row.P)<1e-9
        key=(row.graph,row.phi,row.P)
        arrays=raw.initialNodes.to_numpy()
        if key in seed_cache:
            saved,bounds=seed_cache[key];assert np.array_equal(saved,arrays)
        else:
            c=components[row.graph];bounds=[]
            for text in arrays:
                nodes=np.fromstring(text,sep=';',dtype='int32');assert len(nodes)==len(np.unique(nodes))==100
                assert nodes.min()>=0 and nodes.max()<100000
                bounds.append(c['sizes'][np.unique(c['labels'][nodes])].sum())
            seed_cache[key]=(arrays,np.array(bounds))
        assert (raw.recovered.to_numpy()<=bounds).all()
        if index%250==0:print(f'RAW VERIFIED {index+1}/{len(d)}',flush=True)
    save('smoke_verification.json' if smoke else 'verification.json',dict(verified_at=now(),conditions=len(d),runs=runs,total_runs=len(d)*runs,
        raw_verified=True,rates_verified=True,component_union_bound_verified=True,source_graph_hashes_verified=True,
        SIR_observer_infection_zero=True,zero_rate_verified=True,intervals_verified=True))
    print(f'VERIFIED {len(d)} x {runs}',flush=True)
    return d


def report():
    d=verify();d.to_csv(OUT/'results.csv',index=False)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.font_manager import fontManager,FontProperties
    font='/System/Library/Fonts/Supplemental/Arial Unicode.ttf';fontManager.addfont(font)
    plt.rcParams.update({'font.family':FontProperties(fname=font).get_name(),'font.size':9,'axes.unicode_minus':False})
    audit=pd.read_csv(OUT/'network_audit.csv');hist=pd.read_csv(OUT/'degree_distribution.csv')
    pdfpath=OUT/'SIR_SPIR_ER_SF_comprehensive_ja.pdf';figdir=OUT/'figures';figdir.mkdir(exist_ok=True)
    pages=[]
    def textpage(title,paragraphs,table=None):
        fig=plt.figure(figsize=(11.7,8.3));fig.text(.07,.92,title,fontsize=18)
        y=.83
        for paragraph in paragraphs:
            fig.text(.07,y,paragraph,fontsize=11,va='top',linespacing=1.7);y-=.035*(paragraph.count('\n')+1)+.035
        if table is not None:
            cells,columns=table;ax=fig.add_axes([.06,.09,.88,max(.16,y-.13)]);ax.axis('off')
            t=ax.table(cellText=cells,colLabels=columns,cellLoc='center',loc='center');t.auto_set_font_size(False);t.set_fontsize(9);t.scale(1,1.8)
        return fig
    def finish(fig,title,kind):
        n=len(pages)+1;fig.text(.97,.015,str(n),ha='right',fontsize=8)
        pdf.savefig(fig);fig.savefig(figdir/f'page_{n:03d}_{kind}.png',dpi=110)
        pages.append(dict(page=n,title=title,kind=kind));plt.close(fig)
    def panelpage(title,description):
        fig,axes=plt.subplots(2,3,figsize=(11.7,8.3),sharex=True,sharey=True)
        fig.text(.065,.95,title,fontsize=15,va='top');fig.text(.065,.89,description,fontsize=9,va='top',linespacing=1.5)
        fig.subplots_adjust(left=.075,right=.98,bottom=.10,top=.73,hspace=.35,wspace=.15)
        for i,l in enumerate([1,2]):
            for j,m in enumerate([1,2,3]):
                ax=axes[i,j];ax.set(title=f'λ₁:λ₂={l}:1 ／ μ₁:μ₂={m}:1',xlim=(0,.99))
                ax.grid(ls=':',alpha=.35)
                if i==1:ax.set_xlabel('介入前の1辺感染確率 P')
        return fig,axes
    def selection(graph,phi,policy,model,lr=1,mr=1):
        return d[d.graph.eq(graph)&d.phi.eq(phi)&d.policy.eq(policy)&d.model.eq(model)&d.lambdaRatio.eq(lr)&d.muRatio.eq(mr)].sort_values('P')
    def curve(ax,q,color,label,style='-',y='meanRinf'):
        ax.plot(q.P,q[y],color=color,label=label,ls=style,lw=1.4,marker='o',markersize=2)
        if y=='meanRinf':ax.fill_between(q.P,q.ci95Lower,q.ci95Upper,color=color,alpha=.10)
    with PdfPages(pdfpath) as pdf:
        finish(textpage('SIRとSPIRの比較：ER・configuration SF、平均次数4・8',[
            'N=100,000／初期感染者100人／各条件100試行／P=0〜0.95を0.05刻み、さらに0.99。\n平均は早期終息を含む全試行。R∞は初期100人と感染後に隔離された人も含みます。',
            '4ネットワーク × observerなし・3介入モデル×3つのΦを比較します。\n各図の前の説明を読み、2行×3列の6通りを比べてください。',
            '主図：横軸P・縦軸R∞。追加図：感染規模の減少量、observer感染割合、流行ピーク。\n数値の無限サイズ臨界点や細分化した立ち上がり値は、この報告では推定していません。',
            'PDF内のページ案内は同じ保存先のpage_index.csv、各条件の生データはpoints_r100/。\nネットワーク間のばらつきは含まず、各種類・各平均次数で固定した1 graphを使います。']), '研究条件','methods')
        cells=[]
        for lr in [1,2]:
            for mr in [1,2,3]:cells.append([f'{lr}:1',f'{mr}:1',f'{2*mr/(mr+1):.6f}',f'{2/(mr+1):.6f}'])
        finish(textpage('感染率の対応：同じPへそろえる',[
            'SIRはIから感染、I→Rの率μ=1、λ=P/(1−P)。\nSPIRはPとIの両方から感染し、P→Iがμ₁、I→Rがμ₂です。',
            'SPIRのP=1−[μ₁/(μ₁+λ₁)][μ₂/(μ₂+λ₂)]。\nλ₁:λ₂=a:1を保ったまま、この式を満たすλ₁、λ₂を各Pで逆算します。',
            'μ₁+μ₂=2で時間尺度をそろえます。感染期間の平均を固定する設定ではありません。\nPはobserver介入前の1辺感染確率であり、忠告後の実効感染確率とは異なります。\n同じSIR条件を6パネルで共通利用し、重複計算で異なるSIR曲線を作りません。'],
            (cells,['λ₁:λ₂','μ₁:μ₂','μ₁','μ₂'])),'率の対応','methods')
        finish(textpage('介入・初期条件・検証の読み方',[
            '初期100人はobserver以外から重複なしで一様選択し、全員を同時にI（SIR）／P（SPIR）へ。\nS/P/I/Rと隔離は別です。隔離P/Iは病状が進み、最終Rに数えますが感染を広げません。',
            '新たな隣人がIになった時とobserver自身がIになった時に、即時に介入します。\nobserver自身は必ず隔離。隣人Iの検知では、その検知のきっかけのIを隣人操作から除外。\nobserver自身の発症では除外する隣人はありません。隔離・回復後も監視は続けます。',
            'モデル1：対象の隣人を全員隔離。モデル2：対象の隣人ごと、発動ごとに独立に50%で隔離。\nモデル3：隣人を隔離せず忠告し、受け手への感染率が忠告のたび1/2、1/4、1/8…になります。',
            '確率0の初期100人、非対称率の1辺理論値、4ノードの独立CTMC、隔離と健康状態、\nobserverの自己発症、忠告の累積、configurationの次数保存と再現性を検証しました。\n薄い帯は固定graph・配置での平均の正規近似95%区間。graph間の変動は含みません。']), '介入と検証','methods')
        # The text explicitly precedes the network figures.
        fig,axes=plt.subplots(1,2,figsize=(11.7,8.3));fig.text(.06,.94,'作成したネットワークの性質',fontsize=17)
        fig.text(.06,.86,'左：全nodeに対する最大連結成分の割合。右：実測平均次数。介入前のgraphの性質です。\nSFはランダムstub結合を修復し、次数を保持した20E回の中立swapを試行。有限回の混合を用いる近似です。',fontsize=10,linespacing=1.6)
        fig.subplots_adjust(top=.68,bottom=.15,wspace=.3)
        axes[0].bar(audit.graph,audit.giantFraction);axes[0].set(ylabel='最大連結成分 / N',ylim=(0,1.05))
        axes[1].bar(audit.graph,audit.meanDegree);axes[1].set(ylabel='実測平均次数')
        for ax in axes:ax.grid(axis='y',ls=':',alpha=.3)
        for i,r in enumerate(audit.itertuples()):axes[0].text(i,r.giantFraction+.015,f'{r.giantFraction:.5f}',ha='center');axes[1].text(i,r.meanDegree+.1,f'{r.meanDegree:.5f}',ha='center')
        finish(fig,'ネットワークの最大連結成分と平均次数','networks')
        for g in GRAPHS:
            r=audit.set_index('graph').loc[g];h=hist[hist.graph.eq(g)].sort_values('degree');ccdf=h.fraction.iloc[::-1].cumsum().iloc[::-1]
            fig,axes=plt.subplots(1,2,figsize=(11.7,8.3));fig.text(.06,.94,f'{g}：次数分布と次数の累積分布',fontsize=17)
            description=f'N={int(r.N):,}、辺数={int(r.edges):,}、平均次数={r.meanDegree:.5f}、最大次数={int(r.maxDegree)}、最大成分={int(r.giantSize):,}。\n'
            description+=f'連結成分数={int(r.components)}、孤立node={int(r.isolates)}、次数相関={r.assortativity:.4f}。クラスタ係数（10,000点標本）={r.clusteringSampleMean:.5g}。\n'
            description+=('SFは指数3を目標とする連続Paretoを確率丸めし、次数総和を指定値へ調整。厳密な離散k⁻³分布とは区別します。' if g.startswith('SF') else 'ERは独立な各辺の存在確率を指定して生成。平均次数の指定値からの有限Nの変動を実測のまま報告します。')
            fig.text(.06,.86,description,fontsize=9.5,linespacing=1.7);fig.subplots_adjust(top=.64,bottom=.15,wspace=.25)
            axes[0].plot(h.degree,h.fraction,'o',ms=3);axes[0].set(xlabel='次数 k',ylabel='次数分布 p(k)',yscale='log')
            axes[1].plot(h.degree,ccdf,'o-',ms=2);axes[1].set(xlabel='次数 k',ylabel='Pr(degree ≥ k)',yscale='log')
            if g.startswith('SF'):
                for ax in axes:ax.set_xscale('log')
            for ax in axes:ax.grid(ls=':',alpha=.3)
            finish(fig,f'{g} 次数分布','degree')
        for phi,policy in [(0,'NONE')]+[(f,p) for p in POLICIES for f in PHIS]:
            for g in GRAPHS:
                title=f'{g} ／ Φ={phi:g} ／ {NAMES[policy]}：PとR∞'
                description='この図は同じPでSIR（黒破線）とSPIR（実線）の平均最終感染割合を比べます。上段λ₁:λ₂=1:1、下段2:1。\n左からμ₁:μ₂=1:1、2:1、3:1。各条件100回、初期100人。縦軸の分母は全node数100,000です。'
                if policy=='ADVICE':description+='\n忠告のたび受け手の感染率が半減。observer自身の隔離と、隣人への忠告を区別します。'
                elif policy=='HALF_QUARANTINE':description+='\n50%の乱数は対象隣人ごと・新しい認識ごとに独立。自身の隔離は確実です。'
                else:description+='\n検知・自己発症後の処理は次の感染イベントより先に適用。薄い帯は平均の95%区間です。'
                fig,axes=panelpage(title,description)
                for i,lr in enumerate([1,2]):
                    for j,mr in enumerate([1,2,3]):
                        ax=axes[i,j];curve(ax,selection(g,phi,policy,'SIR'),'black','SIR','--')
                        curve(ax,selection(g,phi,policy,'SPIR',lr,mr),['#2068c8','#d7651a','#17835b'][j],'SPIR')
                        ax.set_ylim(0,1);ax.legend(frameon=False,fontsize=8)
                        if j==0:ax.set_ylabel('平均R∞')
                finish(fig,title,'Rinf')
        # Effect sizes are paired by network and matched-P baseline, not claimed causal confidence intervals.
        delta=[]
        for policy in POLICIES:
            for g in GRAPHS:
                title=f'{g} ／ {NAMES[policy]}：observerによる感染規模の減少'
                fig,axes=panelpage(title,'縦軸は同じネットワーク・同じ率比・同じPの「observerなし平均R∞ − 介入あり平均R∞」。\n正なら感染規模が小さくなったことを示します。色はΦ、破線SIR・実線SPIR。差の信頼区間はこの図では推定していません。')
                for i,lr in enumerate([1,2]):
                    for j,mr in enumerate([1,2,3]):
                        ax=axes[i,j]
                        for phi,color in zip(PHIS,['#148356','#e07820','#8552a3']):
                            for model,style in [('SIR','--'),('SPIR','-')]:
                                l,m=(1,1) if model=='SIR' else (lr,mr)
                                base=selection(g,0,'NONE',model,l,m);q=selection(g,phi,policy,model,l,m)
                                assert np.array_equal(base.P.to_numpy(),q.P.to_numpy())
                                reduction=base.meanRinf.to_numpy()-q.meanRinf.to_numpy()
                                ax.plot(q.P,reduction,color=color,ls=style,lw=1.25,label=f'Φ={phi:g} {model}')
                                for p,v in zip(q.P,reduction):delta.append(dict(graph=g,policy=policy,phi=phi,model=model,lambdaRatio=lr,muRatio=mr,P=p,reduction=v))
                        ax.axhline(0,color='gray',lw=.6);ax.set_ylim(-.10,1)
                        if j==0:ax.set_ylabel('平均R∞の減少量')
                        if i==0 and j==0:ax.legend(frameon=False,fontsize=6.5,ncol=2)
                finish(fig,title,'reduction')
        for g in GRAPHS:
            title=f'{g} ／ Φ=0.3：感染したobserverの割合'
            fig,axes=panelpage(title,'縦軸は感染したobserver数 / 全observer数（30,000人）を試行集計した割合です。全人口が分母ではありません。\n3モデルを同じP・率比で比較します。SIRは隣のIを即時検知して自身を隔離するため感染割合0です。')
            for i,lr in enumerate([1,2]):
                for j,mr in enumerate([1,2,3]):
                    ax=axes[i,j]
                    for policy,color,label in zip(POLICIES,['#1565c0','#dd7c21','#9b3888'],['モデル1','モデル2','モデル3']):
                        curve(ax,selection(g,.3,policy,'SPIR',lr,mr),color,label,y='infectedObserverFraction')
                    ax.axhline(0,color='black',ls='--',label='SIR');ax.set_ylim(0,1)
                    if j==0:ax.set_ylabel('感染observer / 全observer')
                    if i==0 and j==0:ax.legend(frameon=False,fontsize=7)
            finish(fig,title,'observer_infection')
        for g in GRAPHS:
            title=f'{g} ／ observerなし：流行ピーク'
            fig,axes=panelpage(title,'縦軸は各試行の最大同時感染者数/Nを平均した値です。SIRはI、SPIRはP+Iを感染者として数えます。\n最終感染規模が近くても、一度に感染状態にある人の割合が異なるかを比較します。率比・Pは主図と共通です。')
            for i,lr in enumerate([1,2]):
                for j,mr in enumerate([1,2,3]):
                    ax=axes[i,j];curve(ax,selection(g,0,'NONE','SIR'),'black','SIR','--',y='meanPeakFraction')
                    curve(ax,selection(g,0,'NONE','SPIR',lr,mr),'#2068c8','SPIR',y='meanPeakFraction');ax.set_ylim(0,1)
                    if j==0:ax.set_ylabel('最大同時感染者数 / N')
                    ax.legend(frameon=False,fontsize=7)
            finish(fig,title,'peak')
        finish(textpage('事前予想との照合と解釈の範囲',[
            '各点の揺らぎや予想と異なる結果を、そのまま残しています。結果を予想に合わせて修正しません。\nモデル1と2の大小は経験的な比較であり、各試行のすべての曲線に数学的な順序を強制していません。',
            'SFとERでは次数分布も異なります。同じ平均次数だけでネットワークの全てを同一条件とはしません。\nSFの単純化・有限cutoff・固定した1graph・有限Nと100試行の制約の下で解釈してください。',
            'Pは介入前の感染力です。忠告後は受け手ごとに感染率が異なり、元のPを実効感染確率とは呼びません。\nμの比率変更はP→Iの検知時刻だけでなくI期も変えるため、純粋な検知遅延のみの比較ではありません。',
            '全条件の数値はresults.csv、感染減少量はsuppression.csv、予想との数値照合はprediction_checks.csv。\n計算前のpredictions.json、CODE_AUDIT.md、source_snapshot、ネットワークとrawも保存しています。']), '解釈と来歴','interpretation')
    pd.DataFrame(pages).to_csv(OUT/'page_index.csv',index=False)
    pd.DataFrame(delta).to_csv(OUT/'suppression.csv',index=False)
    checks=[]
    for g in GRAPHS:
        for phi in PHIS:
            for model,l,m in [('SIR',1,1)]+[('SPIR',l,m) for l in [1,2] for m in [1,2,3]]:
                for p in [.5,.95]:
                    a=selection(g,phi,'QUARANTINE',model,l,m).set_index('P').loc[p]
                    b=selection(g,phi,'HALF_QUARANTINE',model,l,m).set_index('P').loc[p]
                    checks.append(dict(graph=g,phi=phi,model=model,lambdaRatio=l,muRatio=m,P=p,
                                       deltaHalfMinusFull=b.meanRinf-a.meanRinf,predictedDirection=b.meanRinf>=a.meanRinf))
    pd.DataFrame(checks).to_csv(OUT/'prediction_checks.csv',index=False)
    record=json.loads((OUT/'verification.json').read_text());record.update(pdf_pages=len(pages),pdf_sha256=sha(pdfpath),pdf=pdfpath.name)
    save('verification.json',record);save('RUN_STATUS.json',dict(stage='complete',conditions=len(d),runs=100,total_runs=len(d)*100,pdf=pdfpath.name,pdf_pages=len(pages)))
    print(pdfpath);print(f'{len(pages)} pages; {len(d)*100:,} production runs',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('command',choices=['prepare','verify-smoke','verify','report']);a=parser.parse_args()
    if a.command=='prepare':prepare()
    elif a.command=='verify-smoke':verify(True)
    elif a.command=='verify':verify()
    else:report()
