"""Unattended staged fine-grid study, independent audits, report generation and atomic publishing."""
import hashlib,json,os,platform,shutil,struct,subprocess,sys,time,traceback
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/overnight_sir_spir_20261030'
OLD=ROOT/'out/comprehensive_sir_spir_20261029'
PUBLISH=OLD/'SIR_SPIR_ER_SF_comprehensive_ja.pdf'
CP=str(ROOT/'app/build/classes/java/main')
GS='/usr/local/bin/gs'
POLICIES=['QUARANTINE','HALF_QUARANTINE','ADVICE']
NAMES={'NONE':'observerなし','QUARANTINE':'モデル1：全隣人隔離','HALF_QUARANTINE':'モデル2：50%隣人隔離','ADVICE':'モデル3：忠告ごとに感染を受ける率を半減'}
MODELS=[('SIR',1,1)]+[('SPIR',l,m) for l in [1,2] for m in [1,2,3]]
PS=np.arange(100)/100
COMPLETED=[]


def now():return datetime.now().astimezone().isoformat()
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,obj):
    path=Path(path);temp=path.with_name(path.name+'.tmp');temp.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n');temp.replace(path)
def status(**kw):
    write(OUT/'STATUS.json',dict(updated_at=now(),completed_stages=COMPLETED,**kw))
    (OUT/'PROGRESS.md').write_text('# Overnight SIR/SPIR\n\n'+json.dumps(dict(updated_at=now(),**kw),ensure_ascii=False,indent=2)+'\n\nCompleted: '+', '.join(COMPLETED)+'\n')
    print(now(),kw,flush=True)
def run(args,log=None):
    print('RUN',args,flush=True)
    if log:
        with Path(log).open('a') as f:subprocess.run(args,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)
    else:subprocess.run(args,cwd=ROOT,check=True)
def java(main,*args,log=None):run(['java','-Xmx2g','-cp',CP,main,*map(str,args)],log)
def pdf_pages(path):
    return int(subprocess.check_output([GS,'-q','-dNODISPLAY',f'--permit-file-read={path}',f'-sPDFFile={path}','-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())


def audit_previous():
    status(stage='audit previous study')
    v=json.loads((OLD/'verification.json').read_text());assert v['production_runs']==588000
    for name,h in json.loads((OLD/'raw_sha256.json').read_text()).items():assert sha(OLD/'points_r100'/name)==h,name
    manifest=json.loads((OLD/'source_snapshot/manifest.json').read_text())
    for name,h in manifest.items():assert sha(OLD/'source_snapshot'/name)==h,name
    for name,h in json.loads((OLD/'network_sha256.json').read_text()).items():assert sha(OLD/f'networks/{name}.bin')==h
    write(OUT/'previous_data_audit.json',dict(verified_at=now(),raw_conditions=5880,raw_hashes_verified=True,
        original_archived_source_verified=True,numerical_error_previously_identified=False,
        audit_extension='positive-rate SIR and two-observer independent CTMC; full SI-arc/health/list scan after every small-system event',
        changes='reject unknown model/NaN/invalid ratio plans; add generic graph labels; no epidemic event rule changed',
        plotting='black SIR is now drawn on top with distinct markers; dense measured points and overlay/model-comparison figures added'))


def prepare(folder,initial,graphs,cluster=False):
    folder.mkdir(exist_ok=True);(folder/'networks').mkdir(exist_ok=True)
    source=OUT/'cluster_networks' if cluster else OLD
    for g in graphs:
        target=folder/f'networks/{g}.bin'
        if not target.exists():shutil.copy2(source/f'networks/{g}.bin',target)
    rows=[];audits=[]
    for g in graphs:
        path=folder/f'networks/{g}.bin'
        with path.open('rb') as f:
            n,m=struct.unpack('>ii',f.read(8));edges=np.frombuffer(f.read(),dtype='>i4').reshape(-1,2)
        assert n==100000 and len(edges)==m and (edges[:,0]<edges[:,1]).all() and edges.max()<n
        assert len(np.unique(edges[:,0].astype('int64')*n+edges[:,1]))==m
        degree=np.bincount(edges.ravel(),minlength=n)
        src=np.r_[edges[:,0],edges[:,1]];dst=np.r_[edges[:,1],edges[:,0]]
        offsets=np.r_[0,np.bincount(src,minlength=n).cumsum()];neighbors=dst[np.argsort(src,kind='stable')]
        labels=np.full(n,-1,dtype='int32');sizes=[]
        for seed in range(n):
            if labels[seed]>=0:continue
            idx=len(sizes);queue=[seed];labels[seed]=idx
            for u in queue:
                for v in neighbors[offsets[u]:offsets[u+1]]:
                    if labels[v]<0:labels[v]=idx;queue.append(int(v))
            sizes.append(len(queue))
        np.save(folder/f'{g}_components.npy',labels);np.save(folder/f'{g}_sizes.npy',np.array(sizes));np.save(folder/f'{g}_degree.npy',degree)
        original=pd.read_csv(source/'network_audit.csv').set_index('graph').loc[g]
        assert abs(degree.mean()-int(g[-1]))<.05 and max(sizes)==original.giantSize
        # Exact clustering is mandatory for the added motif configuration, not a sample.
        c=float(original.clusteringExact) if cluster else float(original.clusteringSampleMean)
        if cluster:assert abs(c-.5)<=.001 and degree.min()==degree.max()==int(g[-1])
        audits.append(dict(graph=g,N=n,edges=m,meanDegree=float(degree.mean()),minimumDegree=int(degree.min()),maximumDegree=int(degree.max()),
                           giantSize=max(sizes),giantFraction=max(sizes)/n,components=len(sizes),clustering=c,clusteringExact=cluster))
        for phi,policy in [(0,'NONE')]+[(phi,p) for p in POLICIES for phi in [.1,.3,.5]]:
            for model,l,mr in MODELS:
                for p in PS:
                    ident=f'{g}_f{phi:.1f}_{policy}_{model}_l{l}_m{mr}_P{p:.4f}'.replace('.','p')
                    rows.append(dict(graph=g,phi=phi,policy=policy,model=model,lambdaRatio=l,muRatio=mr,P=p,id=ident))
    pd.DataFrame(audits).to_csv(folder/'network_audit.csv',index=False)
    plan=pd.DataFrame(rows);plan.to_csv(folder/'plan_all.csv',index=False)
    plan[plan.policy.eq('NONE')].to_csv(folder/'plan_baseline.csv',index=False)
    plan[~plan.policy.eq('NONE')].to_csv(folder/'plan_observers.csv',index=False)
    plan[plan.P.isin([0,.5,.99])].to_csv(folder/'plan_smoke.csv',index=False)
    run(['java','--class-path',CP,str(ROOT/'notebooks/ExportComparisonObservers.java'),str(folder),*graphs],folder/'placements.log')
    config=dict(initial=initial,N=100000,runs=100,graphs=graphs,Pstep=.01,Pmax=.99,conditions=len(plan),
        rates='SIR mu=1; lambda1:lambda2=1:1,2:1; mu1:mu2=1:1,2:1,3:1; mu1+mu2=2; inverted matched P',
        seed_policy='uniform without replacement, non-observers, simultaneous; SIR I, SPIR P',
        intervention='each new adjacent I and self-I event; self always quarantined, trigger neighbor I excluded, self onset excludes nobody',
        health='S/P/I/R independent of quarantine; quarantined P/I continue disease progression and count in R; monitoring persists',
        advice='recipient hazard multiplied by 1/2 per advice, including repeated events; outgoing hazard unchanged',
        averaging='all 100 trials incl early extinction, initial cases included',
        graph_kind='clique-motif configuration, constant degree 4/8 and C_local=0.500 +/-0.001' if cluster else 'original fixed ER / degree-constrained SF',
        note='clustered graph degree distribution differs from SF; degree/assortativity/communities also differ, so this is not a pure clustering-only causal comparison' if cluster else '',
        engine_sha256=sha(ROOT/'app/src/main/java/observermodel/comparison/ComparisonSimulator.java'),
        runner_sha256=sha(ROOT/'app/src/main/java/observermodel/comparison/ComparisonStudyMain.java'),
        rates_sha256=sha(ROOT/'app/src/main/java/observermodel/comparison/MatchedRates.java'),
        graph_sha256={g:sha(folder/f'networks/{g}.bin') for g in graphs})
    old=folder/'experiment.json'
    if old.exists():assert json.loads(old.read_text())==config,'Cannot mix incompatible experiments'
    write(old,config)
    if not (folder/'predictions.json').exists():
        write(folder/'predictions.json',dict(recorded_at=now(),settings=config,
            invariants=['zero P yields exactly initial cases','SIR observer infection zero','self onset count=infected observers',
                        'advice quarantines only activated observers','all six rate inversions match P','quarantine never changes health state'],
            hypotheses=['initial=1 permits early extinctions and differences in major-outbreak probability at matched P',
                        'initial=100 tends to yield close no-observer final sizes but different peaks',
                        'dense high-P data should resolve the apparent bend created by the former .95-to-.99 interval',
                        'full quarantine generally suppresses more than independent 50% neighbor quarantine; no fixed rank imposed on advice',
                        'clustered configuration may differ from SF due to motifs, degree distribution and other measured network properties'],
            onset='No infinite-size critical point claimed; no numerical onset inferred from a coarse plot.'))
    snap=folder/'source_snapshot';manifest={}
    sources=list((ROOT/'app/src/main/java/observermodel/comparison').glob('*.java'))+list((ROOT/'app/src/test/java/observermodel/comparison').glob('*.java'))
    sources += [ROOT/'notebooks/overnight_comparison.py',ROOT/'scripts/run-comparison-overnight.sh',ROOT/'notebooks/ExportComparisonObservers.java',
                ROOT/'app/src/main/java/observermodel/spir/ObserverSampler.java',ROOT/'app/src/main/java/observermodel/experiment/SeedDerivation.java']
    for source in sources:
        rel=source.relative_to(ROOT);target=snap/rel;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source,target);manifest[str(rel)]=sha(source)
    write(snap/'manifest.json',manifest)
    return config


def simulate(folder,config,part,runs):
    log=folder/f'run_{part}_r{runs}.log'
    args=['java','-Xmx2g','-cp',CP,'observermodel.comparison.ComparisonStudyMain',f'--out={folder}',f'--plan={folder}/plan_{part}.csv',f'--runs={runs}',f'--initial={config["initial"]}','--parallelism=8']
    with log.open('a') as f:
        process=subprocess.Popen(args,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
        while process.poll() is None:
            if (OUT/'STOP').exists():
                process.terminate();process.wait();raise RuntimeError('Stopped via workspace STOP file')
            count=sum(1 for _ in (folder/f'points_r{runs}').glob('*.csv.gz'))
            status(stage=folder.name,activity=part,runs_per_point=runs,completed_conditions=count,total_conditions=config['conditions'],pid=process.pid)
            time.sleep(15)
        if process.returncode:raise RuntimeError(f'Java failed ({process.returncode}); see {log}')


def verify(folder,config,smoke=False):
    runs=3 if smoke else 100;part='smoke' if smoke else None
    paths=[folder/'summary_plan_smoke_r3.csv'] if smoke else [folder/'summary_plan_baseline_r100.csv',folder/'summary_plan_observers_r100.csv']
    d=pd.concat([pd.read_csv(p) for p in paths],ignore_index=True)
    plan=pd.read_csv(folder/('plan_smoke.csv' if smoke else 'plan_all.csv'))
    assert len(d)==len(plan) and set(d.id)==set(plan.id) and d.runs.eq(runs).all() and d.initial.eq(config['initial']).all() and d.N.eq(100000).all()
    masks={(g,phi):np.fromfile(folder/f'observers/{g}_{round(phi*10)}.bin',dtype='uint8') for g in config['graphs'] for phi in [.1,.3,.5]}
    comps={g:np.load(folder/f'{g}_components.npy') for g in config['graphs']};sizes={g:np.load(folder/f'{g}_sizes.npy') for g in config['graphs']}
    seed_cache={};hashes={}
    for i,row in enumerate(d.itertuples()):
        path=folder/f'points_r{runs}/{row.id}.csv.gz';r=pd.read_csv(path);assert len(r)==runs and np.array_equal(r.run,np.arange(runs)) and r.randomSeed.nunique()==runs
        assert (r.recovered==config['initial']+r.transmissions).all() and r.recovered.between(config['initial'],100000).all()
        assert (r.selfDetections==r.infectedObservers).all() and (r.detections>=r.activated).all()
        assert (r.activated>=r.infectedObservers).all() and (r.activated<=round(row.phi*100000)).all()
        if row.policy=='ADVICE':assert (r.quarantined==r.activated).all()
        else:assert r.warned.eq(0).all()
        if row.model=='SIR':assert r.infectedObservers.eq(0).all()
        if row.P==0:assert r.recovered.eq(config['initial']).all()
        if row.phi==0:assert np.isnan(row.infectedObserverFraction) and r[['infectedObservers','detections','selfDetections','warned','quarantined']].eq(0).all().all()
        else:assert abs(r.infectedObservers.mean()/(row.phi*100000)-row.infectedObserverFraction)<1e-12
        v=r.recovered.to_numpy()/100000;sd=v.std(ddof=1);half=1.96*sd/np.sqrt(runs)
        assert abs(v.mean()-row.meanRinf)<1e-12 and abs(sd-row.sdRinf)<1e-12
        assert abs(max(0,v.mean()-half)-row.ci95Lower)<1e-12 and abs(min(1,v.mean()+half)-row.ci95Upper)<1e-12
        assert abs(r.recovered.ge(1000).mean()-row.majorProbability)<1e-12
        p=row.lambda2/(row.lambda2+1) if row.model=='SIR' else 1-row.mu1/(row.mu1+row.lambda1)*row.mu2/(row.mu2+row.lambda2)
        assert abs(p-row.P)<1e-9
        if row.model=='SPIR':
            assert abs(row.mu1/row.mu2-row.muRatio)<1e-9
            if row.P>0:assert abs(row.lambda1/row.lambda2-row.lambdaRatio)<1e-9
        key=(row.graph,row.phi,row.P);text=r.initialNodes.astype(str).to_numpy()
        if key in seed_cache:
            saved,bound=seed_cache[key];assert np.array_equal(saved,text)
        else:
            bound=[];mask=masks[(row.graph,row.phi)] if row.phi else np.zeros(100000,dtype='uint8')
            for s in text:
                nodes=np.fromstring(s,sep=';',dtype='int32');assert len(nodes)==len(np.unique(nodes))==config['initial']
                assert nodes.min()>=0 and nodes.max()<100000 and not mask[nodes].any()
                bound.append(sizes[row.graph][np.unique(comps[row.graph][nodes])].sum())
            bound=np.array(bound);seed_cache[key]=(text,bound)
        assert (r.recovered.to_numpy()<=bound).all()
        hashes[path.name]=sha(path)
        if i%1000==0:status(stage=folder.name,activity='raw verification',verified_conditions=i+1,total_conditions=len(d))
    for g,h in config['graph_sha256'].items():assert sha(folder/f'networks/{g}.bin')==h
    for p,h in json.loads((folder/'source_snapshot/manifest.json').read_text()).items():assert sha(ROOT/p)==h,p
    write(folder/('smoke_verification.json' if smoke else 'verification.json'),dict(complete=True,conditions=len(d),runs=runs,total_runs=len(d)*runs,verified_at=now(),raw_verified=True,rates_verified=True,placements_verified=True,source_graph_verified=True))
    if not smoke:write(folder/'raw_sha256.json',hashes);d.to_csv(folder/'results.csv',index=False)
    return d


def report(folder,config,d):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.font_manager import fontManager,FontProperties
    font='/System/Library/Fonts/Supplemental/Arial Unicode.ttf';fontManager.addfont(font)
    plt.rcParams.update({'font.family':FontProperties(fname=font).get_name(),'font.size':9})
    target=folder/'report_ja.pdf';index=[];palette=['#1765bc','#e27613','#168258','#bd3554','#8656ac','#16a0ad']
    def get(g,phi,policy,model,l=1,m=1):return d[d.graph.eq(g)&d.phi.eq(phi)&d.policy.eq(policy)&d.model.eq(model)&d.lambdaRatio.eq(l)&d.muRatio.eq(m)].sort_values('P')
    def line(ax,q,color,label,sir=False,y='meanRinf'):
        ax.plot(q.P,q[y],color=color,label=label,ls='--' if sir else '-',lw=1.8 if sir else 1.15,zorder=6 if sir else 3,
            marker='o' if sir else None,markevery=10,markersize=3,markerfacecolor='white')
        if y=='meanRinf':ax.fill_between(q.P,q.ci95Lower,q.ci95Upper,color=color,alpha=.08,zorder=1)
    def base(title,text,shape=(2,3),sharex=True):
        fig,axes=plt.subplots(*shape,figsize=(11.7,8.3),squeeze=False,sharex=sharex)
        fig.text(.06,.95,title,fontsize=15,va='top');fig.text(.06,.89,text,fontsize=9,va='top',linespacing=1.6)
        fig.subplots_adjust(left=.075,right=.98,top=.74,bottom=.10,hspace=.38,wspace=.23)
        for ax in axes.flat:ax.grid(ls=':',alpha=.3);ax.set_xlim(0,.99);ax.set_xlabel('P（実測0.01刻み）')
        return fig,axes
    with PdfPages(target) as pdf:
        def finish(fig,title):
            page=len(index)+1;fig.text(.975,.012,str(page),ha='right',fontsize=8)
            fig.canvas.draw();renderer=fig.canvas.get_renderer()
            for t in fig.texts:
                box=t.get_window_extent(renderer)
                while (box.x1>fig.bbox.width-4 or box.x0<0) and t.get_fontsize()>8:
                    t.set_fontsize(t.get_fontsize()-.5);box=t.get_window_extent(renderer)
                if box.x0<0 or box.y0<0 or box.x1>fig.bbox.width+1 or box.y1>fig.bbox.height+1:
                    raise RuntimeError('Figure text outside page: '+t.get_text())
            pdf.savefig(fig)
            if page in [1,2,3] or '6比率' in title or '3介入' in title:
                preview=folder/'previews';preview.mkdir(exist_ok=True);fig.savefig(preview/f'page_{page:03d}.png',dpi=110)
            plt.close(fig);index.append(dict(page=page,title=title))
        fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,f'SIR/SPIR再監査・細刻み比較：初期{config["initial"]}人',fontsize=19)
        texts=[f'N=100,000、各点100回平均、P=0〜0.99を0.01刻み。全{len(d):,}条件、{len(d)*100:,}試行。',
            'SIR μ=1。SPIRはλ₁:λ₂=1:1,2:1、μ₁:μ₂=1:1,2:1,3:1、μ₁+μ₂=2。\nPは介入前の1辺感染確率。各比率を保ってλ₁、λ₂を逆算しています。',
            '初期nodeは非observerから重複なしで一様選択。SIRはI、SPIRはPへ同時に配置。\nR∞は初期感染者を含む全試行平均。早期終息を除外しません。',
            '新たな隣人Iとobserver自身のI化で毎回発動。自身は必ず隔離。隣人Iの検知ではそのIを除外。\nモデル1は隣人全員隔離、モデル2は隣人ごとに50%隔離、モデル3は忠告ごとに受け手の感染率が半減。\n隔離はS/P/I/Rとは別。隔離P/Iも進行・回復し、隔離後も元graphで監視します。',
            '図の説明は各図の上に掲載。黒いSIR線は描画順を上にし、白抜きマーカーで識別します。\n95%帯は固定graph・observer配置での平均の正規近似区間。graph間の変動は含みません。',
            ('追加CLは次数一定4/8のclique-motif configuration。SFとは次数分布も異なります。\nクラスタ係数だけを変更した因果比較とは解釈せず、degree・連結成分も併せて確認します。' if config['note'] else 'ER/SFは前回と同じ保存済みgraph。各Φの配置も固定。条件間の比較でgraphを変更しません。')]
        y=.83
        for t in texts:fig.text(.06,y,t,fontsize=10,va='top',linespacing=1.6);y-=.04*(t.count('\n')+1)+.035
        finish(fig,'共通条件とモデル規則')
        audits=pd.read_csv(folder/'network_audit.csv')
        for g in config['graphs']:
            a=audits.set_index('graph').loc[g];degree=np.load(folder/f'{g}_degree.npy');ks,counts=np.unique(degree,return_counts=True)
            fig,axes=base(f'{g}：ネットワーク監査',f'実測平均次数={a.meanDegree:.6f}、最大連結成分/N={a.giantFraction:.6f}、成分数={int(a.components)}、最大次数={int(a.maximumDegree)}。\nクラスタ係数={a.clustering:.6f}（'+('全nodeで厳密計算' if a.clusteringExact else '前回監査の10,000点標本')+'）。左は次数分布、右は最大成分割合。',shape=(1,2),sharex=False)
            axes[0,0].plot(ks,counts/100000,'o',ms=3);axes[0,0].set(xlim=(max(0,ks.min()-1),ks.max()+1),xlabel='次数k',ylabel='p(k)',yscale='log')
            axes[0,1].bar([g],[a.giantFraction]);axes[0,1].set(xlim=(-.8,.8),xlabel='',ylabel='最大連結成分/N',ylim=(0,1.05))
            finish(fig,f'{g} ネットワーク監査')
        settings=[(0,'NONE')]+[(phi,p) for p in POLICIES for phi in [.1,.3,.5]]
        # Full faceted main figures, and a common small-P window for each strongly suppressed page.
        for phi,policy in settings:
            for g in config['graphs']:
                title=f'{g} ／ 初期{config["initial"]}人 ／ Φ={phi:g} ／ {NAMES[policy]}'
                fig,axes=base(title,'縦軸R∞、横軸P。上段λ₁:λ₂=1:1、下段2:1。左からμ₁:μ₂=1:1,2:1,3:1。\n黒破線・白抜き丸SIR、実線SPIR。値が近い曲線は重なります。各点は100回の実測平均、帯は平均の95%区間。')
                for i,l in enumerate([1,2]):
                    for j,m in enumerate([1,2,3]):
                        ax=axes[i,j];line(ax,get(g,phi,policy,'SPIR',l,m),palette[j],'SPIR');line(ax,get(g,phi,policy,'SIR'),'black','SIR',True)
                        ax.set(title=f'λ₁:λ₂={l}:1、μ₁:μ₂={m}:1',ylim=(0,1),ylabel='平均R∞');ax.legend(fontsize=7,frameon=False)
                finish(fig,title)
        # All six SPIR ratios on the SAME axes; panels show observer fractions.
        for g in config['graphs']:
            for policy in ['NONE']+POLICIES:
                phis=[0] if policy=='NONE' else [.1,.3,.5]
                title=f'{g} ／ 6比率を同じ軸に重ねる ／ {NAMES[policy]}'
                fig,axes=base(title,'各パネル内でSPIRの全6比率と共通のSIRを重ねます。色と凡例は（λ₁:λ₂, μ₁:μ₂）を表します。\n同じPでも検知・隔離の時刻が変わり、曲線の順序は条件で変わり得ます。Φごとの違いも比較してください。',shape=(len(phis),1))
                for ax,phi in zip(axes.flat,phis):
                    for (model,l,m),color in zip(MODELS[1:],palette):line(ax,get(g,phi,policy,model,l,m),color,f'({l}:1, {m}:1)')
                    line(ax,get(g,phi,policy,'SIR'),'black','SIR',True);ax.set(title=f'Φ={phi:g}',ylabel='平均R∞',ylim=(0,1));ax.legend(fontsize=7,frameon=False,ncol=4)
                finish(fig,title)
        # Exact same graph, phi and rate pair, comparing all three policies and both disease models.
        for g in config['graphs']:
            for phi in [.1,.3,.5]:
                title=f'{g} ／ Φ={phi:g} ／ 3介入モデルを同条件で比較'
                fig,axes=base(title,'同じgraph・Φ・率比・Pで、モデル1/2/3を比較します。色は介入モデル、破線はSIR、実線はSPIRです。\n上段λ比1:1、下段2:1。各列はμ比1:1,2:1,3:1。全曲線を同じ縦軸範囲に表示しています。')
                for i,l in enumerate([1,2]):
                    for j,m in enumerate([1,2,3]):
                        ax=axes[i,j]
                        for number,(policy,color) in enumerate(zip(POLICIES,palette[:3]),1):
                            line(ax,get(g,phi,policy,'SPIR',l,m),color,f'M{number} SPIR')
                            line(ax,get(g,phi,policy,'SIR'),color,f'M{number} SIR',True)
                        ax.set(title=f'λ比{l}:1、μ比{m}:1',ylim=(0,1),ylabel='平均R∞')
                        if i==0 and j==0:ax.legend(fontsize=6.5,ncol=2,frameon=False)
                finish(fig,title)
        for g in config['graphs']:
            title=f'{g} ／ observerなし：大流行確率・条件付き規模・ピーク'
            fig,axes=base(title,'上：R∞≥1%となった試行割合。中：その試行だけの平均R∞（該当0回は未定義）。下：最大同時感染者数/N。\n全6比率とSIRを比較します。初期1人では早期終息の差と、大流行した場合の規模を分けて解釈してください。',shape=(3,1))
            for ax,y,label in zip(axes.flat,['majorProbability','meanRinfGivenMajor','meanPeakFraction'],['大流行試行割合','大流行時の平均R∞','最大同時感染者数/N']):
                for (model,l,m),color in zip(MODELS[1:],palette):line(ax,get(g,0,'NONE',model,l,m),color,f'({l}:1,{m}:1)',y=y)
                line(ax,get(g,0,'NONE','SIR'),'black','SIR',True,y);ax.set(ylabel=label,ylim=(0,1));ax.legend(fontsize=6.5,ncol=4,frameon=False)
            finish(fig,title)
        # Zooms retain every curve in the common P<=0.5 window.
        for g in config['graphs']:
            for phi,policy in settings[1:]:
                q=d[d.graph.eq(g)&d.phi.eq(phi)&d.policy.eq(policy)&d.P.le(.5)]
                if q.ci95Upper.max()>.2:continue
                upper=q.ci95Upper.max()*1.12
                title=f'拡大：{g} ／ Φ={phi:g} ／ {NAMES[policy]}'
                fig,axes=base(title,f'P≤0.5の共通範囲、縦軸0〜{upper:.4f}の拡大図。全曲線の95%区間上端が0.2以下の条件を選択。\n全範囲の主図は前に掲載しています。数値の無限サイズ臨界点や、厳密な立ち上がり点を推定する図ではありません。')
                for i,l in enumerate([1,2]):
                    for j,m in enumerate([1,2,3]):
                        ax=axes[i,j]
                        s=get(g,phi,policy,'SPIR',l,m);s=s[s.P.le(.5)];r=get(g,phi,policy,'SIR');r=r[r.P.le(.5)]
                        line(ax,s,palette[j],'SPIR');line(ax,r,'black','SIR',True);ax.set(xlim=(0,.5),ylim=(0,upper),title=f'λ比{l}:1、μ比{m}:1',ylabel='平均R∞');ax.legend(fontsize=7,frameon=False)
                finish(fig,title)
    pd.DataFrame(index).to_csv(folder/'page_index.csv',index=False)
    assert pdf_pages(target)==len(index)
    v=json.loads((folder/'verification.json').read_text());v.update(pdf_pages=len(index),pdf_sha256=sha(target));write(folder/'verification.json',v)
    return target


def publish():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import fontManager,FontProperties
    font='/System/Library/Fonts/Supplemental/Arial Unicode.ttf';fontManager.addfont(font);plt.rcParams['font.family']=FontProperties(fname=font).get_name()
    front=OUT/'completed_stages_ja.pdf';fig=plt.figure(figsize=(11.7,8.3));fig.text(.07,.92,'SIR/SPIR：0.01刻み・再監査後の比較結果',fontsize=20)
    fig.text(.07,.82,'このPDFには、計算・全件検証・図の作成が完了した段階だけを収録しています。\n初期100人 → 初期1人 → クラスタ付きconfigurationの順に追加します。\n図の前に説明を置き、章のしおりから各条件へ移動できます。',fontsize=12,linespacing=1.8)
    offset=2;sections=[];y=.62;total=0
    for name in COMPLETED:
        folder=OUT/name;cfg=json.loads((folder/'experiment.json').read_text());idx=pd.read_csv(folder/'page_index.csv')
        title=f'初期{cfg["initial"]}人 ／ '+('クラスタ付きconfiguration（C≈0.5）' if name.startswith('cluster') else 'ER・SF、平均次数4・8')
        fig.text(.07,y,f'{offset}〜{offset+len(idx)-1}ページ：{title}',fontsize=12);y-=.09
        sections.append((title,offset,idx,folder/'report_ja.pdf'));offset+=len(idx);total+=cfg['conditions']*100
    fig.text(.07,.15,f'収録済み：{len(COMPLETED)}段階、計{total:,}試行。初期人数・分母・率・network条件は各章に明記。',fontsize=11)
    fig.savefig(front);plt.close(fig)
    marks=[]
    def txt(s):return '<FEFF'+s.encode('utf-16-be').hex().upper()+'>'
    for title,start,idx,pdf in sections:
        marks.append(f'[ /Title {txt(title)} /Page {start} /Count {-len(idx)} /OUT pdfmark')
        for r in idx.itertuples():marks.append(f'[ /Title {txt(r.title)} /Page {start+r.page-1} /OUT pdfmark')
    marks.append('[ /PageMode /UseOutlines /DOCVIEW pdfmark');mark=OUT/'bookmarks.ps';mark.write_text('\n'.join(marks)+'\n',encoding='ascii')
    target=OUT/'SIR_SPIR_fine_all_completed_ja.pdf';temp=OUT/'publish.tmp.pdf'
    run([GS,'-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite','-dAutoRotatePages=/None',f'-sOutputFile={temp}',str(front),*[str(s[3]) for s in sections],str(mark)])
    assert pdf_pages(temp)==offset-1;temp.replace(target)
    if not (OUT/'original_pdf_backup.pdf').exists():
        shutil.copy2(PUBLISH,OUT/'original_pdf_backup.pdf')
        archive=OUT/'prior_report_metadata';archive.mkdir(exist_ok=True)
        for name in ['ARTIFACTS.json','verification.json','page_index.csv']:
            if (OLD/name).exists():shutil.copy2(OLD/name,archive/name)
    tmp=PUBLISH.with_name(PUBLISH.name+'.night.tmp');shutil.copy2(target,tmp);tmp.replace(PUBLISH)
    write(OUT/'ARTIFACTS.json',dict(pdf=str(target),published_pdf=str(PUBLISH),pages=offset-1,completed_stages=COMPLETED,
                                  total_runs=total,pdf_sha256=sha(target),updated_at=now()))
    write(OLD/'CURRENT_PDF.json',dict(pdf=str(PUBLISH),source_study=str(OUT),source_artifacts=str(OUT/'ARTIFACTS.json'),
        original_coarse_pdf_backup=str(OUT/'original_pdf_backup.pdf'),completed_stages=COMPLETED,pages=offset-1,pdf_sha256=sha(target)))


def main():
    OUT.mkdir(exist_ok=True);audit_previous()
    stages=[('initial100',100,['ER4','SF4','ER8','SF8'],False),('initial1',1,['ER4','SF4','ER8','SF8'],False),
            ('cluster_initial100',100,['CL4','CL8'],True),('cluster_initial1',1,['CL4','CL8'],True)]
    for name,initial,graphs,cluster in stages:
        folder=OUT/name
        if (folder/'COMPLETED.json').exists():
            COMPLETED.append(name);continue
        status(stage=name,activity='prepare, audit and record predictions')
        if cluster:java('observermodel.comparison.CliqueConfiguration',OUT/'cluster_networks',log=OUT/'cluster_generation.log')
        cfg=prepare(folder,initial,graphs,cluster)
        simulate(folder,cfg,'smoke',3);verify(folder,cfg,True)
        simulate(folder,cfg,'baseline',100);simulate(folder,cfg,'observers',100)
        status(stage=name,activity='all raw verification')
        data=verify(folder,cfg);status(stage=name,activity='PDF rendering')
        report(folder,cfg,data);COMPLETED.append(name)
        publish();write(folder/'COMPLETED.json',dict(completed_at=now(),conditions=cfg['conditions'],runs=cfg['conditions']*100))
        status(stage=name,activity='stage complete, PDF published')
    status(stage='complete',activity='all four stages complete',total_production_runs=8400000)


if __name__=='__main__':
    try:main()
    except BaseException as error:
        OUT.mkdir(exist_ok=True);(OUT/'ERROR.txt').write_text(traceback.format_exc());status(stage='failed',error=str(error),error_log=str(OUT/'ERROR.txt'));raise
