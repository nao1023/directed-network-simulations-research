"""Preregistered, gated P-phi mapping and finite-size/seed/rule diagnostics."""
from pathlib import Path
from datetime import datetime
import hashlib
import json
import os
import shutil
import struct
import subprocess
import traceback

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/phase_plane_sir_spir_20261104'
GRAPHS=['ER4','SF4','ER8','SF8']
POLICIES=['QUARANTINE','HALF_QUARANTINE','ADVICE']
RATIOS=[(1,1),(1,2),(1,3),(2,1),(2,2),(2,3)]
CP=str(OUT/'classes')+':'+str(ROOT/'app/build/classes/java/main')
KEYS=['N','graph','phi','P','policy','model','lambdaRatio','muRatio','initial','rule']


def now():return datetime.now().astimezone().isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(name,obj):
    p=OUT/name;p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_name(p.name+'.tmp');tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n');tmp.replace(p)
def status(stage,**kw):
    write('STATUS.json',dict(updated_at=now(),stage=stage,**kw));print(now(),stage,kw,flush=True)
def run(args,log):
    with (OUT/log).open('a') as f:subprocess.run(list(map(str,args)),cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)


def prepare():
    OUT.mkdir(exist_ok=True)
    if (OUT/'PREPARED.json').exists():return
    status('preflight')
    write('predictions.json',dict(recorded_at=now(),master_seed=2026110407,
      question='Does the onset boundary move, or only outbreak probability/size? Map P-phi and test graph/size/seed/rule sensitivity.',
      models='SIR S-I-R; SPIR S-P-I-R; P and I infectious; P invisible to observers; initial I/P respectively',
      ordering='all initial seeds installed simultaneously; immediate detection on every new neighbor-I and observer self-I before next stochastic event',
      intervention='include triggering I; own isolation certain; model1 all neighbors; model2 independent 50% per neighbor/event; model3 cumulative recipient-hazard halving; monitoring continues after isolation/recovery',
      quarantine='separate from health; isolated S protected; isolated P/I continue to R and count as infected; no transmission from/to isolated nodes',
      initialization='non-observers uniformly without replacement; primary initial=1; sensitivity initial=round(.001*N); no conditioning on survival',
      rates='SIR mu=1; SPIR mu1+mu2=2, ratios 1:1/2:1/3:1; lambda ratios1:1/2:1; invert matched no-intervention edge probability P',
      sweep='pilot N1000 one graph/type 20 runs, P .10 and phi .10; full N2000 three independent graphs/type 30 runs, P .05 and phi .10, Pmax .99 phiMax .9',
      invariants=['P=0 gives exactly seed count','SIR observer infection zero','recovered=initial+transmissions',
                  'selfDetections=infectedObservers','no-observer dynamics rule-independent','initial nodes non-observers','component upper bound'],
      empirical_hypotheses=['more observers usually suppress but no imposed monotonicity',
         'no imposed SIR/SPIR ordering; larger P may change both survival and conditional size',
         'finite-size SF cutoff changes with N; size comparisons do not isolate N alone',
         'early extinction changes mean more strongly for one seed; single-seed and fixed-density onsets need not coincide'],
      metrics=['unconditional mean Rinf','Pr(Rinf>=.05)','E[Rinf | Rinf>=.05]',
               'major-outbreak sensitivities .01/.10','paired SPIR-SIR differences'],
      onset_definitions=dict(mean='first upward mean Rinf=.01 crossing',
          probability='first upward Pr(Rinf>=.05)=.10 crossing',
          sensitivity='mean Rinf=.005/.05 and Pr(Rinf>=.01/.10)=.10',
          interpretation='operational finite-size curves; no claim of infinite-size critical point'),
      refinement='all ER/SF4/8, phi .1/.3/.5/.7/.9, model1 equal rates; union of SIR/SPIR mean1% and major5%-prob10% brackets; refine P to .01 with 150 trials/graph',
      sizes='same preselected refined P coordinates at N1000/2000/8000, three graphs, 80 trials/graph; both one seed and .1% seed density',
      rule_check='same N2000 refined coordinates, equal ratios/model1, old trigger-exclusion versus current inclusion; 80 trials/graph',
      independent_unit='network/observer permutation replicate (3); trials within fixed graph are conditional; pooled MC interval alone is not ensemble uncertainty',
      observer_denominator='infected observers / total observers; phi=0 undefined; conditional observer categories not analyzed',
      gating='independent CTMC + network preflight + smoke -> pilot verification/PDF -> full maps verification -> refinement -> size/rule verification -> final report',
      uncertainty='graph-mean t intervals (df=2) for pointwise differences; hierarchical graph+trial bootstrap on refined onset curves, censored no-crossing recorded; no simultaneous coverage',
      boundary_selection='first measured upward crossing, all recrossings retained; no isotonic smoothing; interpolation only for stated operational boundary estimate; no measured heatmap cells invented'))
    source=OUT/'source_snapshot';source.mkdir(exist_ok=True)
    files=[ROOT/'notebooks/PhasePlaneStudy.java',ROOT/'notebooks/IncludeTriggerSimulator.java',
           ROOT/'notebooks/IncludeTriggerAllPoliciesCheck.java',Path(__file__),ROOT/'notebooks/phase_plane_report.py',
           ROOT/'app/src/main/java/observermodel/comparison/ComparisonSimulator.java',
           ROOT/'app/src/main/java/observermodel/comparison/MatchedRates.java',
           ROOT/'app/src/main/java/observermodel/comparison/StudyGraphs.java',
           ROOT/'app/src/main/java/observermodel/spir/ObserverSampler.java',
           ROOT/'app/src/main/java/observermodel/experiment/SeedDerivation.java']
    manifest={}
    for f in files:
        dest=source/f.relative_to(ROOT);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
        manifest[str(f.relative_to(ROOT))]=sha(f)
    write('source_manifest.json',manifest)
    archived=ROOT/'out/include_trigger_full_20261103/initial100/source_snapshot/notebooks/IncludeTriggerSimulator.java'
    assert sha(ROOT/'notebooks/IncludeTriggerSimulator.java')==sha(archived)
    (OUT/'CODE_AUDIT.md').write_text('# Pre-production review\n\n'
      'The trigger-including engine is byte-identical to the previously validated engine. '
      'The old engine is included only for the explicit trigger-exclusion sensitivity. '
      'Reviewed all simultaneous initial infections, exact proposal thinning with time advanced on rejection, '
      'self-I and adjacent-I intervention ordering, isolation separate from health, and continuing observer monitoring. '
      'New driver checks arguments, inverse P, per-run counts, seeds and includes independent graph/run provenance. '
      'Observer masks are nested prefixes of the same random permutation as phi increases. '
      'No attempt is made to infer an infinite-size critical point from a finite seed-density map. '
      'Independent all-policy CTMC validation and separate smoke trials gate the pilot.\n')
    (OUT/'classes').mkdir(exist_ok=True)
    run(['javac','-cp',CP,'-d',OUT/'classes',ROOT/'notebooks/IncludeTriggerSimulator.java',
         ROOT/'notebooks/PhasePlaneStudy.java',ROOT/'notebooks/IncludeTriggerAllPoliciesCheck.java'],'compile.log')
    run(['java','-Xmx256m','-cp',CP,'observermodel.comparison.IncludeTriggerAllPoliciesCheck',OUT/'independent_validation.csv'],'validation.log')
    val=pd.read_csv(OUT/'independent_validation.csv');assert len(val)==12
    assert ((val.sampleMean-val.exactMean).abs()<=6*val.SE+.01).all()
    run(['java','-Xmx512m','-cp',CP,'observermodel.comparison.PhasePlaneStudy',OUT,'prepare'],'network_generation.log')
    audit_networks()
    write('PREPARED.json',dict(time=now(),independent_validation_runs=240000,network_audit=True))


def audit_networks():
    audits=pd.read_csv(OUT/'network_audit.csv');assert len(audits)==36
    hashes={}
    for row in audits.itertuples():
        key=f'{row.N}_{row.graph}_{row.replica}';file=OUT/f'networks/{key}.bin'
        data=file.read_bytes();n,m=struct.unpack('>ii',data[:8]);edges=np.frombuffer(data[8:],dtype='>i4').reshape(-1,2)
        assert n==row.N and m==row.edges and len(edges)==m
        assert (edges[:,0]<edges[:,1]).all() and edges.min()>=0 and edges.max()<n
        assert len(np.unique(edges[:,0].astype('int64')*n+edges[:,1]))==m
        degree=np.bincount(edges.ravel(),minlength=n);assert abs(degree.mean()-row.meanDegree)<1e-10
        assert abs(np.mean(degree**2)-row.meanDegreeSquared)<1e-10
        adjacent=[[] for _ in range(n)]
        for u,v in edges:adjacent[u].append(v);adjacent[v].append(u)
        labels=np.full(n,-1);sizes=[]
        for u in range(n):
            if labels[u]>=0:continue
            q=[u];labels[u]=len(sizes)
            for v in q:
                for w in adjacent[v]:
                    if labels[w]<0:labels[w]=len(sizes);q.append(w)
            sizes.append(len(q))
        assert max(sizes)==row.giantSize and len(sizes)==row.components
        np.savez_compressed(OUT/f'networks/{key}_components.npz',labels=labels,sizes=np.array(sizes))
        previous=np.zeros(n,dtype='u1')
        for fi in range(10):
            path=OUT/f'networks/obs_{key}_{fi}.bin';mask=np.fromfile(path,dtype='u1')
            assert len(mask)==n and mask.sum()==round(fi*n/10) and (mask>=previous).all()
            previous=mask;hashes[str(path.relative_to(OUT))]=sha(path)
        hashes[str(file.relative_to(OUT))]=sha(file)
    write('network_sha256.json',hashes)


def point(n,g,j,phi,p,policy,model,lr,mr,initial,runs,rule='include'):
    key=f'N{n}_{g}_g{j}_f{phi:.2f}_P{p:.4f}_{policy}_{model}_l{lr}_m{mr}_i{initial}_{rule}'.replace('.','p')
    return dict(id=key,N=n,graph=g,replica=j,phi=round(phi,4),P=round(p,6),policy=policy,model=model,
                lambdaRatio=lr,muRatio=mr,initial=initial,runs=runs,rule=rule)


def map_plan(n,runs,replicas,ps,ratios,initial):
    rows=[]
    for g in GRAPHS:
        for j in range(replicas):
            for phi in np.arange(10)/10:
                for policy in ['NONE'] if phi==0 else POLICIES:
                    for model,l,m in [('SIR',1,1)]+[('SPIR',l,m) for l,m in ratios]:
                        for p in ps:rows.append(point(n,g,j,phi,p,policy,model,l,m,initial,runs))
    return pd.DataFrame(rows)


def simulate(stage,plan):
    complete=OUT/f'{stage}_VERIFIED.json'
    if complete.exists():return pd.read_csv(OUT/f'{stage}_aggregate.csv')
    assert len(plan)>0 and not plan.id.duplicated().any()
    # Save and hash the exact chosen coordinates before the Java process starts.
    target=OUT/f'{stage}.csv'
    if target.exists():assert pd.read_csv(target).equals(plan.reset_index(drop=True)), 'Changed existing plan'
    else:plan.to_csv(target,index=False)
    write(stage+'_before_run.json',dict(time=now(),conditions=len(plan),trials=int(plan.runs.sum()),plan_sha256=sha(target)))
    status(stage,activity='simulation',conditions=len(plan),trials=int(plan.runs.sum()))
    run(['java','-Xmx512m','-cp',CP,'observermodel.comparison.PhasePlaneStudy',OUT,'run',target],stage+'.log')
    status(stage,activity='verify_raw',conditions=len(plan))
    return verify(stage,plan)


def verify(stage,plan):
    d=pd.read_csv(OUT/f'{stage}_summary.csv')
    assert len(d)==len(plan) and set(d.id)==set(plan.id)
    for c in ['N','graph','replica','phi','P','policy','model','lambdaRatio','muRatio','initial','runs','rule']:
        left=d.set_index('id').loc[plan.id,c].to_numpy();right=plan[c].to_numpy()
        assert (np.allclose(left,right,atol=1e-12,rtol=0) if np.issubdtype(left.dtype,np.number) else np.array_equal(left,right)),c
    components={};masks={};seed_cache={};raw_hash={};records=[]
    for i,row in enumerate(d.itertuples()):
        path=OUT/f'{stage}_raw/{row.id}.csv.gz';r=pd.read_csv(path,dtype={'initialNodes':str})
        assert len(r)==row.runs and r.run.tolist()==list(range(row.runs)) and r.randomSeed.nunique()==row.runs
        assert (r.recovered==row.initial+r.transmissions).all() and r.recovered.between(row.initial,row.N).all()
        assert (r.selfDetections==r.infectedObservers).all() and (r.activated>=r.infectedObservers).all()
        assert (r.activated<=round(row.phi*row.N)).all()
        if row.model=='SIR':assert r.infectedObservers.eq(0).all()
        if row.P==0:assert r.recovered.eq(row.initial).all()
        if row.policy=='ADVICE':assert (r.quarantined==r.activated).all()
        else:assert r.warned.eq(0).all()
        if row.phi==0:assert r[['infectedObservers','detections','quarantined','warned']].eq(0).all().all()
        else:assert abs(r.infectedObservers.mean()/(row.phi*row.N)-row.infectedObserverFraction)<1e-10
        p=row.lambda2/(1+row.lambda2) if row.model=='SIR' else 1-row.mu1/(row.mu1+row.lambda1)*row.mu2/(row.mu2+row.lambda2)
        assert abs(p-row.P)<1e-9
        if row.model=='SPIR':
            assert abs(row.mu1/row.mu2-row.muRatio)<1e-9
            if row.P:assert abs(row.lambda1/row.lambda2-row.lambdaRatio)<1e-9
        vals=r.recovered.to_numpy()/row.N
        assert abs(vals.mean()-row.meanRinf)<1e-10 and abs(vals.std(ddof=1)-row.sdRinf)<1e-10
        for threshold,col in [(.01,'major1'),(.05,'major5'),(.10,'major10')]:
            assert abs(np.mean(r.recovered>=np.ceil(threshold*row.N))-getattr(row,col))<1e-10
        large=vals[r.recovered>=np.ceil(.05*row.N)]
        if len(large):assert abs(large.mean()-row.conditionalR5)<1e-10
        else:assert pd.isna(row.conditionalR5)
        key=f'{row.N}_{row.graph}_{row.replica}'
        if key not in components:
            a=np.load(OUT/f'networks/{key}_components.npz');components[key]=(a['labels'],a['sizes'])
        mk=(key,round(row.phi*10))
        if mk not in masks:masks[mk]=np.fromfile(OUT/f'networks/obs_{key}_{mk[1]}.bin',dtype='u1')
        labels,sizes=components[key]
        for sample in r.itertuples():
            nodes=np.fromstring(sample.initialNodes,sep=';',dtype=int)
            assert len(nodes)==len(np.unique(nodes))==row.initial and nodes.min()>=0 and nodes.max()<row.N
            assert not masks[mk][nodes].any() and sample.recovered<=sizes[np.unique(labels[nodes])].sum()
        sk=(row.N,row.graph,row.replica,row.phi,row.P,row.initial)
        signatures=r[['randomSeed','initialNodes']].to_numpy()
        if sk in seed_cache:assert np.array_equal(seed_cache[sk],signatures)
        else:seed_cache[sk]=signatures
        raw_hash[path.name]=sha(path)
        # Sufficient raw-count sums retain exact denominators for conditional means.
        record={c:getattr(row,c) for c in KEYS+['replica','runs']}
        record.update(meanRinf=vals.mean(),major1=np.mean(vals>=.01),major5=np.mean(vals>=.05),major10=np.mean(vals>=.10),
                      large5count=len(large),large5sum=float(large.sum()),conditionalR5=float(large.mean()) if len(large) else np.nan)
        records.append(record)
        if i%5000==0:status(stage,activity='verify_raw',verified=i,total=len(d))
    raw=pd.DataFrame(records);aggregate=[]
    for key,q in raw.groupby(KEYS,dropna=False):
        a=dict(zip(KEYS,key));a.update(graphs=len(q),runs=int(q.runs.sum()))
        for metric in ['meanRinf','major1','major5','major10']:
            v=q[metric].to_numpy();a[metric]=float(v.mean())
            half=4.303*v.std(ddof=1)/np.sqrt(len(v)) if len(v)>1 else np.nan
            a[metric+'Lower']=max(0,a[metric]-half) if np.isfinite(half) else np.nan
            a[metric+'Upper']=min(1,a[metric]+half) if np.isfinite(half) else np.nan
        a['large5count']=int(q.large5count.sum());a['conditionalR5']=q.large5sum.sum()/a['large5count'] if a['large5count'] else np.nan
        aggregate.append(a)
    result=pd.DataFrame(aggregate);result.to_csv(OUT/f'{stage}_aggregate.csv',index=False)
    raw.to_csv(OUT/f'{stage}_by_graph.csv',index=False)
    for name,h in json.loads((OUT/'network_sha256.json').read_text()).items():assert sha(OUT/name)==h
    for name,h in json.loads((OUT/'source_manifest.json').read_text()).items():assert sha(ROOT/name)==h,name
    write(stage+'_raw_sha256.json',raw_hash)
    write(stage+'_VERIFIED.json',dict(complete=True,time=now(),conditions=len(d),trials=int(d.runs.sum()),all_raw_counts_verified=True,
        source_and_graph_verified=True,matched_initial_and_run_seeds=True,averaging='graphs equally weighted; conditional size weighted by outbreak counts'))
    return result


def crossing(p,y,level):
    p=np.asarray(p);y=np.asarray(y);hits=np.flatnonzero(y>=level)
    if not len(hits):return (np.nan,np.nan,np.nan,0)
    k=int(hits[0]);recross=int(np.sum((y[1:]>=level)&(y[:-1]<level)))
    if k==0:return (p[0],p[0],p[0],recross)
    estimate=p[k-1]+(level-y[k-1])/(y[k]-y[k-1])*(p[k]-p[k-1])
    return (float(estimate),p[k-1],p[k],recross)


def boundaries(stage,d):
    rows=[]
    group=[c for c in KEYS if c!='P']
    for key,q in d.groupby(group):
        q=q.sort_values('P')
        for metric,level,label in [('meanRinf',.005,'mean0.5%'),('meanRinf',.01,'mean1%'),('meanRinf',.05,'mean5%'),
             ('major1',.1,'Pr(size1%)=10%'),('major5',.1,'Pr(size5%)=10%'),('major10',.1,'Pr(size10%)=10%')]:
            value,lo,hi,recross=crossing(q.P,q[metric],level)
            rows.append(dict(zip(group,key))|dict(definition=label,metric=metric,level=level,estimate=value,bracketLow=lo,bracketHigh=hi,
                upwardCrossings=recross,status='not reached' if np.isnan(value) else 'measured bracket/interpolated estimate'))
    result=pd.DataFrame(rows);result.to_csv(OUT/f'{stage}_boundaries.csv',index=False);return result


def refinement_plan(d):
    rows=[];chosen=[]
    for g in GRAPHS:
        for phi in [.1,.3,.5,.7,.9]:
            grid={0.,.99}
            for model in ['SIR','SPIR']:
                q=d[(d.graph==g)&np.isclose(d.phi,phi)&(d.policy=='QUARANTINE')&(d.model==model)&(d.lambdaRatio==1)&(d.muRatio==1)].sort_values('P')
                for metric,level in [('meanRinf',.01),('major5',.1)]:
                    value,lo,hi,_=crossing(q.P,q[metric],level)
                    if np.isnan(value):continue
                    # Include a .02 margin and extend to high-P endpoint if censored.
                    grid.update(np.round(np.arange(max(0,lo-.02),min(.99,hi+.02)+.0001,.01),4))
            for p in sorted(grid):
                chosen.append(dict(graph=g,phi=phi,P=p))
                for j in range(3):
                    for model in ['SIR','SPIR']:rows.append(point(2000,g,j,phi,p,'QUARANTINE',model,1,1,1,150))
    pd.DataFrame(chosen).to_csv(OUT/'selected_boundary_coordinates.csv',index=False)
    return pd.DataFrame(rows)


def size_plan():
    coords=pd.read_csv(OUT/'selected_boundary_coordinates.csv');rows=[]
    for r in coords.itertuples():
        for n in [1000,2000,8000]:
            for initial in sorted({1,round(.001*n)}):
                for j in range(3):
                    for model in ['SIR','SPIR']:rows.append(point(n,r.graph,j,r.phi,r.P,'QUARANTINE',model,1,1,initial,80))
    return pd.DataFrame(rows)


def rule_plan():
    rows=[]
    for r in pd.read_csv(OUT/'selected_boundary_coordinates.csv').itertuples():
        for j in range(3):
            for rule in ['include','exclude']:
                for model in ['SIR','SPIR']:rows.append(point(2000,r.graph,j,r.phi,r.P,'QUARANTINE',model,1,1,1,80,rule))
    return pd.DataFrame(rows)


def main():
    os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
    prepare()
    # A separate 24-condition smoke gate covers all policies, both diseases and endpoints.
    smoke=map_plan(1000,3,1,[0,.99],[(1,1)],1)
    smoke=smoke[(smoke.graph=='ER4')&smoke.phi.isin([0,.3])].reset_index(drop=True)
    simulate('smoke',smoke)
    pilot=simulate('pilot',map_plan(1000,20,1,[i/10 for i in range(10)]+[.99],[(1,1)],1))
    boundaries('pilot',pilot)
    from phase_plane_report import report
    report('pilot',pilot,final=False)
    status('pilot_complete',pdf=str(OUT/'pilot_phase_plane_ja.pdf'))
    full=simulate('maps',map_plan(2000,30,3,[i/20 for i in range(20)]+[.99],RATIOS,1))
    boundaries('maps',full);report('maps',full,final=False)
    density=simulate('density',map_plan(2000,30,3,[i/20 for i in range(20)]+[.99],[(1,1)],2))
    boundaries('density',density)
    refine=simulate('refine',refinement_plan(full));boundaries('refine',refine)
    sizes=simulate('sizes',size_plan());boundaries('sizes',sizes)
    rules=simulate('rules',rule_plan());boundaries('rules',rules)
    report('maps',full,final=True)
    completed={s:json.loads((OUT/f'{s}_VERIFIED.json').read_text()) for s in ['pilot','maps','density','refine','sizes','rules']}
    write('COMPLETED.json',dict(time=now(),stages=completed,validation_runs=240000,
          note='stage trial counts are completed executions; size/refine/rule include exact seed reruns and are not added as independent samples',
          pdf=str(OUT/'P_phi_SIR_SPIR_report_ja.pdf')))
    status('complete',pdf=str(OUT/'P_phi_SIR_SPIR_report_ja.pdf'))


def pdf_count(path):
    return int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={path}',
          f'-sPDFFile={path}','-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())


if __name__=='__main__':
    try:main()
    except BaseException as error:
        OUT.mkdir(exist_ok=True);(OUT/'ERROR.txt').write_text(traceback.format_exc());status('failed',error=str(error));raise
