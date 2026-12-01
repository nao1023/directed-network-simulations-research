"""Audited Phi=0 comparison: 1 initial case/1000 runs vs 100 initial cases/100 runs."""
import argparse
import hashlib
import json
import shutil
import struct
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from audited_observer_study import MODELS

ROOT = Path(__file__).resolve().parents[1]
PARENT = ROOT/'out/audited_observer_er_ba_n100000'
BASE = PARENT/'phi0'
OUT = PARENT/'phi0_seed100_r100'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(name, data):
    (OUT/name).write_text(json.dumps(data, ensure_ascii=False, indent=2)+'\n')


def prepare():
    OUT.mkdir(exist_ok=True)
    if list(OUT.glob('raw_*.csv.gz')):
        raise RuntimeError('Do not replace predictions after simulation data exist.')
    hashes = json.loads((PARENT/'network_sha256.json').read_text())
    audit = []
    for net in ['ER','BA']:
        source=PARENT/f'networks/{net}.bin'
        assert digest(source)==hashes[f'{net}.bin']
        with source.open('rb') as f:
            n,m=struct.unpack('>ii',f.read(8)); edges=np.frombuffer(f.read(),dtype='>i4').reshape(-1,2)
        assert n==100000 and len(edges)==m and (edges[:,0]<edges[:,1]).all()
        assert edges.min()>=0 and edges.max()<n
        assert len(np.unique(edges[:,0].astype('int64')*n+edges[:,1]))==m
        degree=np.bincount(edges.ravel(),minlength=n)
        parent=np.arange(n); sizes=np.ones(n,dtype='int64')
        def find(u):
            while parent[u]!=u:
                parent[u]=parent[parent[u]];u=parent[u]
            return u
        for u,v in edges:
            a,b=find(int(u)),find(int(v))
            if a==b:continue
            if sizes[a]<sizes[b]:a,b=b,a
            parent[b]=a;sizes[a]+=sizes[b]
        labels=np.array([find(i) for i in range(n)])
        np.savez_compressed(OUT/f'components_{net}.npz',labels=labels,sizes=sizes)
        row=dict(networkType=net,N=n,edges=m,meanDegree=float(degree.mean()),
                 giantSize=int(sizes.max()),giantFraction=float(sizes.max()/n),components=int((parent==np.arange(n)).sum()))
        original=pd.read_csv(PARENT/'network_audit.csv').set_index('networkType').loc[net]
        assert all(np.isclose(row[k],original[k]) for k in row if k!='networkType')
        assert abs(row['meanDegree']-4)<.03
        audit.append(row);print('PREFLIGHT',row,flush=True)
    pd.DataFrame(audit).to_csv(OUT/'network_audit.csv',index=False)
    save('network_sha256.json',hashes)
    for name in ['plan_phi0.csv','plan_smoke.csv']:shutil.copy2(BASE/name,OUT/name)
    save('predictions.json',dict(recorded_at=datetime.now().astimezone().isoformat(),
        settings=dict(N=100000,phi=0,initial=100,runs=100,P='0..0.90 step 0.05',
                      graphs='exact same persisted ER/BA graphs as baseline',
                      initial_policy='100 distinct uniformly sampled nodes, simultaneously infected',
                      initial_state='I in SIR; P in SPIR',rates='SIR mu=1; SPIR (mu1,mu2)=(0.5,1.5),(1,1); lambda1=lambda2 inverted from matched P',
                      events='exact Gillespie, both P and I transmit; no observers/detection/quarantine',
                      averaging='all 100 runs including extinctions; initial 100 included in Rinf'),
        invariants=['P=0 gives exactly 100 cases and Rinf=0.001','100 unique recorded initial nodes per run',
                    'cases = 100 + transmission events','final cases bounded by the union of components containing initial nodes'],
        hypotheses=['Increasing initial cases reduces early extinctions and raises mean Rinf at intermediate P.',
                    'At P=0.5 and 0.7, SIR/SPIR mean gaps should shrink relative to the 1-seed baseline as major-outbreak probability approaches 1.',
                    'Near onset finite-size seeding effects remain; equal curves are not an exact requirement.'],
        numerical_onset='Not estimated; this artifact is only the requested graph comparison.'))
    (OUT/'CODE_AUDIT.md').write_text('''# Review before production\n\nThe existing simulator already samples multiple simultaneous initial cases without replacement and sets all initial states before any detection. A diagnostic overload now forwards the requested count and records every initial node; stochastic event rules are unchanged. The focused runner permits only Phi=0 and matched-P plans. It uses mu=1 for SIR and the recorded (mu1,mu2) for SPIR. Every run checks 100 unique initial nodes, initial state I/P, cases=initial+transmissions, no quarantine/detection/immunization and the P=0 invariant. Seeds and all 100 node IDs are saved. Graph checks precede epidemic runs. Tests include independent disjoint-edge expected final counts with two uniformly selected seeds, diagnostic/ordinary equivalence with 1/3/all nodes initially infected, reuse at zero rate and a runner integration test. Initial seed count and run count are separate arguments and recorded in both outputs. The old 1-seed data and PDF are only read, never overwritten.\n''')
    baseline_files=[BASE/'results.csv',BASE/'phi0_P_Rinf_ja.pdf',PARENT/'audited_observer_report_ja.pdf']
    save('baseline_sha256.json',{str(p.relative_to(ROOT)):digest(p) for p in baseline_files})
    paths=list((ROOT/'app/src/main/java/observermodel/spir').rglob('*.java'))
    paths += [ROOT/'app/src/main/java/observermodel/experiment/SeedDerivation.java',Path(__file__).resolve(),
              ROOT/'app/src/test/java/observermodel/spir/experiment/NoObserverInitialSeedsMainTest.java',ROOT/'app/build.gradle']
    snapshot=OUT/'source_snapshot';manifest={}
    for path in paths:
        rel=path.relative_to(ROOT);target=snapshot/rel;target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(path,target);manifest[str(rel)]=digest(path)
    (snapshot/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    save('RUN_STATUS.json',dict(stage='prepared',conditions=114,runs_per_point=100))


def validate(smoke=False):
    runs=20 if smoke else 100
    stem=f'{"plan_smoke" if smoke else "plan_phi0"}_k100_r{runs}'
    data=pd.read_csv(OUT/f'summary_{stem}.csv')
    raw=pd.read_csv(OUT/f'raw_{stem}.csv.gz')
    plan=pd.read_csv(OUT/('plan_smoke.csv' if smoke else 'plan_phi0.csv'))
    assert set(data.id)==set(plan.id) and len(data)==len(plan)
    assert len(raw)==len(data)*runs and data.runs.eq(runs).all() and data.N.eq(100000).all()
    assert data.phi.eq(0).all() and data.initialInfectedCount.eq(100).all()
    component_maps={net:np.load(OUT/f'components_{net}.npz') for net in ['ER','BA']}
    selected_by_point={}
    for row in data.itertuples():
        r=raw[raw.id.eq(row.id)]
        assert np.array_equal(r.run,np.arange(runs)) and r.randomSeed.nunique()==runs
        assert r.initialInfectedCount.eq(100).all()
        components=component_maps[row.networkType]
        for sample in r.itertuples():
            nodes=np.array([int(x) for x in sample.initialNodes.split(';')])
            assert len(nodes)==len(np.unique(nodes))==100 and nodes.min()>=0 and nodes.max()<100000
            union_size=components['sizes'][np.unique(components['labels'][nodes])].sum()
            assert 100<=sample.recoveredCount<=union_size
            key=(row.networkType,row.value,sample.run)
            if key in selected_by_point:assert selected_by_point[key]==sample.initialNodes
            else:selected_by_point[key]=sample.initialNodes
        fractions=r.recoveredCount.to_numpy()/100000
        assert abs(fractions.mean()-row.meanRinf)<1e-12
        sd=fractions.std(ddof=1);half=1.96*sd/np.sqrt(runs)
        assert abs(sd-row.sdRinf)<1e-12
        assert abs(max(0,fractions.mean()-half)-row.ci95Lower)<1e-12
        assert abs(min(1,fractions.mean()+half)-row.ci95Upper)<1e-12
        assert r.recoveredCount.ge(1000).sum()==row.majorRuns
        if row.value==0:assert r.recoveredCount.eq(100).all()
        p=row.lambda1/(row.lambda1+1) if row.model=='SIR' else 1-row.mu1/(row.lambda1+row.mu1)*row.mu2/(row.lambda2+row.mu2)
        assert abs(p-row.value)<1e-10
    for path,expected in json.loads((OUT/'source_snapshot/manifest.json').read_text()).items():assert digest(ROOT/path)==expected
    for name,expected in json.loads((OUT/'network_sha256.json').read_text()).items():assert digest(PARENT/'networks'/name)==expected
    for path,expected in json.loads((OUT/'baseline_sha256.json').read_text()).items():assert digest(ROOT/path)==expected
    print(f'VERIFIED {len(data)} conditions x {runs} runs; 100 distinct initial nodes per run',flush=True)
    return data


def report():
    data=validate();baseline=pd.read_csv(BASE/'results.csv')
    assert len(baseline)==114 and baseline.runs.eq(1000).all() and baseline.phi.eq(0).all()
    assert set(baseline.id)==set(data.id)
    for row in baseline.itertuples():
        raw=pd.read_csv(BASE/f'points_r1000/{row.id}.csv.gz')
        assert len(raw)==1000 and abs(raw.recoveredCount.mean()/100000-row.meanRinf)<1e-12
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import fontManager,FontProperties
    font_path='/System/Library/Fonts/Supplemental/Arial Unicode.ttf';fontManager.addfont(font_path)
    plt.rcParams.update({'font.family':FontProperties(fname=font_path).get_name(),'font.size':9})
    fig,axes=plt.subplots(3,2,figsize=(11.7,8.3),sharex=True,sharey=True)
    labels=['SIR：μ=1','SPIR：μ₁=0.5, μ₂=1.5','SPIR：μ₁=1, μ₂=1']
    for i,((model,mu1,mu2),label,color) in enumerate(zip(MODELS,labels,['black','#e53935','#1e64ef'])):
        for j,net in enumerate(['ER','BA']):
            ax=axes[i,j]
            for d,style,marker,legend in [(baseline,'--','o','初期1人・1,000回平均（前回）'),(data,'-','s','初期100人・100回平均（今回）')]:
                q=d[d.networkType.eq(net)&d.model.eq(model)&d.mu1.eq(mu1)].sort_values('value')
                ax.plot(q.value,q.meanRinf,ls=style,marker=marker,markersize=2.4,lw=1.5,color=color,label=legend)
                ax.fill_between(q.value,q.ci95Lower,q.ci95Upper,color=color,alpha=.10)
            ax.set(title=f'{net} ／ {label}',xlim=(0,.9),ylim=(0,1));ax.grid(ls=':',alpha=.35)
            ax.legend(loc='upper left',frameon=False,fontsize=8)
            if j==0:ax.set_ylabel('平均最終感染割合 R∞')
            if i==2:ax.set_xlabel('1辺あたり感染確率 P')
    fig.suptitle('Φ=0：初期感染者1人と100人の比較',fontsize=16,y=.98)
    fig.text(.5,.035,'N=100,000 ／ 同じ固定ER・BA、平均次数ER=3.99516・BA=3.99994 ／ P=0〜0.90、0.05刻み',ha='center',fontsize=8.5)
    fig.text(.5,.012,'R∞は初期感染者を含む全試行平均。陰影：平均の95%区間（固定graphでの試行間変動）。初期感染者は重複なし・同時に配置。',ha='center',fontsize=8)
    fig.subplots_adjust(left=.07,right=.98,top=.90,bottom=.11,hspace=.35,wspace=.10)
    pdf=OUT/'phi0_initial1_vs100_P_Rinf.pdf'
    fig.savefig(pdf);fig.savefig(OUT/'phi0_initial1_vs100_P_Rinf.png',dpi=220);plt.close(fig)
    data.to_csv(OUT/'results.csv',index=False)
    comparison=baseline.merge(data,on=['id','networkType','phi','axis','value','model','mu1','mu2'],suffixes=('_initial1','_initial100'),validate='one_to_one')
    comparison['deltaMeanRinf']=comparison.meanRinf_initial100-comparison.meanRinf_initial1
    comparison.to_csv(OUT/'comparison.csv',index=False)
    checks=[]
    for net in ['ER','BA']:
        for p in [.5,.7]:
            for model,mu1,mu2 in MODELS[1:]:
                gaps=[]
                for d in [baseline,data]:
                    q=d[d.networkType.eq(net)&d.value.eq(p)]
                    sir=q[q.model.eq('SIR')].iloc[0];sp=q[q.model.eq(model)&q.mu1.eq(mu1)].iloc[0]
                    gaps.append(float(sp.meanRinf-sir.meanRinf))
                checks.append(dict(networkType=net,P=p,mu1=mu1,gapInitial1=gaps[0],gapInitial100=gaps[1],gapShrank=abs(gaps[1])<abs(gaps[0])))
    save('prediction_checks.json',checks)
    save('verification.json',dict(N=100000,phi=0,initial=100,runs_per_point=100,conditions=114,total_runs=11400,
        all_raw_verified=True,initial_nodes_verified=True,source_and_graph_hashes_verified=True,baseline_unchanged=True,
        seed_component_union_bound_verified=True,pdf=str(pdf.relative_to(ROOT)),pdf_sha256=digest(pdf),
        expected_gap_shrank=sum(x['gapShrank'] for x in checks),gap_comparisons=len(checks)))
    save('RUN_STATUS.json',dict(stage='complete',conditions=114,runs_per_point=100,total_runs=11400))
    print(pdf)
    print(pd.DataFrame(checks).to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('command',choices=['prepare','validate-smoke','report'])
    command=parser.parse_args().command
    if command=='prepare':prepare()
    elif command=='validate-smoke':validate(True)
    else:report()
