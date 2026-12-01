"""Production P-phi maps at the original N100000 / initial100 / 100-trial settings."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import time
import traceback

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/phase_plane_original_n100000_20261104'
OLD=ROOT/'out/include_trigger_full_20261103/initial100'
PUBLISH=ROOT/'out/phase_plane_sir_spir_20261104'
GRAPHS=['ER4','SF4','ER8','SF8']
PHIS=[i/10 for i in range(10)]
POLICIES=['QUARANTINE','HALF_QUARANTINE','ADVICE']
MODELS=[('SIR',1,1)]+[('SPIR',l,m) for l in [1,2] for m in [1,2,3]]
CP=str(OUT/'classes')+':'+str(ROOT/'app/build/classes/java/main')


def now():return __import__('datetime').datetime.now().astimezone().isoformat()
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(name,obj):
    path=OUT/name;path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.tmp');temp.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n');temp.replace(path)
def status(stage,**kw):
    write('STATUS.json',dict(updated_at=now(),stage=stage,**kw));print(now(),stage,kw,flush=True)
def pdf_count(path):
    return int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={path}',f'-sPDFFile={path}',
           '-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())
def crossing(p,y,level):
    p=np.asarray(p);y=np.asarray(y);hits=np.flatnonzero(y>=level)
    if not len(hits):return np.nan,np.nan,np.nan,0
    i=int(hits[0]);count=int(np.sum((y[1:]>=level)&(y[:-1]<level)))
    if i==0:return p[0],p[0],p[0],count
    value=p[i-1]+(level-y[i-1])/(y[i]-y[i-1])*(p[i]-p[i-1])
    return float(value),p[i-1],p[i],count


def run(args,log):
    with (OUT/log).open('a') as f:subprocess.run(list(map(str,args)),cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)


def plan():
    rows=[]
    for g in GRAPHS:
        for phi in PHIS:
            for policy in ['NONE'] if phi==0 else POLICIES:
                for model,l,m in MODELS:
                    for pi in range(100):
                        p=pi/100
                        ident=f'{g}_f{phi:.1f}_{policy}_{model}_l{l}_m{m}_P{p:.4f}'.replace('.','p')
                        rows.append(dict(graph=g,phi=phi,policy=policy,model=model,lambdaRatio=l,muRatio=m,P=p,id=ident))
    d=pd.DataFrame(rows);assert len(d)==78400 and not d.id.duplicated().any();return d


def prepare():
    OUT.mkdir(exist_ok=True)
    if (OUT/'PREPARED.json').exists():return
    status('preflight_original_scale')
    write('predictions.json',dict(recorded_at=now(),
      user_instruction='Small start is validation only. Produce the original-scale research maps and overwrite the previously delivered phase-plane PDFs after full completion/verification.',
      settings=dict(N=100000,initial=100,runs=100,graphs=GRAPHS,graphs_per_type=1,master_seed=20261029,
         P_grid='0..0.99 step0.01',phi_grid='0..0.9 step0.1',lambda_ratios=['1:1','2:1'],mu_ratios=['1:1','2:1','3:1'],mu1_plus_mu2=2,SIR_mu=1),
      disease='SIR S-I-R; SPIR S-P-I-R; both P/I infectious; initial SIR I/SPIR P; P invisible to observers',
      event_order='install all 100 non-observer initial infections simultaneously, then deterministic detection; every subsequent new neighboring I and observer self-I triggers immediately before next stochastic event',
      isolation='trigger I included; own isolation certain; isolated P/I progress to R and count in Rinf; isolated S protected; no transmission from/to isolated nodes; monitoring/repeated intervention continue after isolation/recovery',
      policies='all neighbor quarantine / independent50% neighbor quarantine / cumulative halving of recipient hazard per advice',
      observer_placement='same original graph and master seed; independently seeded by phi as in original study; fixed across disease/rate comparisons; preserve saved phi=.1/.3/.5 masks, not replace with nested small-study masks',
      matching='invert the no-intervention one-edge transmissibility P; do not equate P with phi or the presymptomatic state',
      invariants=['P=0 recovers exactly100','SIR observer infections=0','recovered=100+transmissions',
                  'selfDetections=infectedObservers','initial nodes non-observers','component upper bound','matched seed/initials across models/rates/policies at same graph/phi/P'],
      hypotheses=['same qualitative differences may persist at original scale; no imposed SIR/SPIR ordering',
                  '100 simultaneous seeds change extinction probability relative to the pilot',
                  'higher phi often suppresses but no enforced monotonicity','unknown/censored crossings retained'],
      averaging='all100 trials per fixed original graph/placement; early extinction included; fixed-graph conditional uncertainty, not independent-graph uncertainty',
      metrics=['meanRinf','Pr(Rinf>=5%)','E[Rinf|Rinf>=5%]','paired SPIR-SIR differences','observer infections / total observers'],
      observer_denominator='total observers; phi=0 undefined; no conditional observer-category fractions analyzed',
      onsets='first upward meanRinf=.01 and Pr(size>=5%)=.10 crossings; sensitivity mean=.005/.05, outbreak size=.01/.10; measured P brackets <=.01; interpolation labeled; no infinite-size critical point claim',
      reuse='28000 verified original-scale conditions at phi0/.1/.3/.5; exact graph/source/raw hash audit before linking; add50400 conditions/5040000 trials; total78400 conditions/7840000 saved outcomes',
      preflight='reuse successful small-system CTMC/pilot validation of unchanged kernel, audit original graphs, compile phi-expanded runner, new-phi smoke and bitwise replay of known original-scale trials',
      publishing='archive current small-scale PDFs and metadata; overwrite both original phase-plane PDF paths only after all production conditions and raw checks pass'))
    cfg=json.loads((OLD/'experiment.json').read_text());v=json.loads((OLD/'verification.json').read_text())
    assert v['complete'] and v['conditions']==28000 and v['raw_verified']
    assert cfg['N']==100000 and cfg['initial']==cfg['runs']==100
    kernel=ROOT/'notebooks/IncludeTriggerSimulator.java'
    assert sha(kernel)==cfg['engine_sha256']==sha(OLD/'source_snapshot/notebooks/IncludeTriggerSimulator.java')
    assert sha(ROOT/'app/src/main/java/observermodel/comparison/MatchedRates.java')==cfg['rates_sha256']
    small=ROOT/'out/phase_plane_sir_spir_20261104'
    assert json.loads((small/'FINALIZED.json').read_text())['complete']
    check=pd.read_csv(small/'independent_validation.csv');assert len(check)==12
    assert ((check.sampleMean-check.exactMean).abs()<=6*check.SE+.01).all()
    src=OUT/'source_snapshot';src.mkdir(exist_ok=True)
    runner=(ROOT/'notebooks/IncludeTriggerStudyMain.java').read_text()
    original_runner=runner
    assert runner.count('Set.of(0.,.1,.3,.5)')==1 and runner.count('new double[]{0,.1,.3,.5}')==1
    runner=runner.replace('IncludeTriggerStudyMain','OriginalScalePhasePlaneMain')
    runner=runner.replace('Set.of(0.,.1,.3,.5)','Set.of(0.,.1,.2,.3,.4,.5,.6,.7,.8,.9)')
    runner=runner.replace('new double[]{0,.1,.3,.5}','new double[]{0,.1,.2,.3,.4,.5,.6,.7,.8,.9}')
    restored=runner.replace('OriginalScalePhasePlaneMain','IncludeTriggerStudyMain').replace(
        'Set.of(0.,.1,.2,.3,.4,.5,.6,.7,.8,.9)','Set.of(0.,.1,.3,.5)').replace(
        'new double[]{0,.1,.2,.3,.4,.5,.6,.7,.8,.9}','new double[]{0,.1,.3,.5}')
    assert restored==original_runner,'Runner must differ only in class name/phi list'
    (src/'OriginalScalePhasePlaneMain.java').write_text(runner)
    exporter=(ROOT/'notebooks/ExportComparisonObservers.java').read_text()
    assert exporter.count('new double[]{.1,.3,.5}')==1
    exporter=exporter.replace('new double[]{.1,.3,.5}','new double[]{0,.1,.2,.3,.4,.5,.6,.7,.8,.9}')
    (src/'ExportComparisonObservers.java').write_text(exporter)
    shutil.copy2(kernel,src/kernel.name)
    for p in [Path(__file__),ROOT/'notebooks/original_scale_phase_report.py',ROOT/'notebooks/phase_plane_report.py',
              ROOT/'app/src/main/java/observermodel/comparison/MatchedRates.java',ROOT/'notebooks/IncludeTriggerStudyMain.java']:
        dest=src/p.relative_to(ROOT);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
    write('source_manifest.json',{str(p.relative_to(src)):sha(p) for p in src.rglob('*') if p.is_file()})
    (OUT/'CODE_AUDIT.md').write_text('# Original-scale production review\n\n'
      'Kernel unchanged and hash-identical to validated small-study and original-scale sources. '
      'The runner differs from the original only in class name and allowed/iterated observer fractions. '
      'All graph files, master seed, per-phi observer seed, per-P epidemic seed, rates, initial100 and100 trials are preserved. '
      'Reused raw files are hash checked and linked read-only by convention; no writes to original raw. '
      'New-phi smoke and known-condition replay must pass before production. '
      'Fixed graph/placement intervals must not be labeled as graph-ensemble uncertainty.\n')
    (OUT/'classes').mkdir(exist_ok=True)
    shutil.copytree(ROOT/'app/build/classes/java/main/observermodel',OUT/'classes/observermodel',dirs_exist_ok=True)
    run(['javac','-cp',CP,'-d',OUT/'classes',src/'OriginalScalePhasePlaneMain.java',src/'IncludeTriggerSimulator.java',src/'ExportComparisonObservers.java'],'compile.log')
    write('class_manifest.json',{str(p.relative_to(OUT/'classes')):sha(p) for p in (OUT/'classes').rglob('*.class')})
    (OUT/'networks').mkdir(exist_ok=True)
    audit=pd.read_csv(ROOT/'out/comprehensive_sir_spir_20261029/network_audit.csv')
    audit['replica']=0;audit['clustering']=audit.clusteringSampleMean
    for g,h in cfg['graph_sha256'].items():
        source=OLD/f'networks/{g}.bin';assert sha(source)==h
        target=OUT/f'networks/{g}.bin'
        if not target.exists():shutil.copy2(source,target)
        assert sha(target)==h
        data=target.read_bytes();n,m=struct.unpack('>ii',data[:8]);edges=np.frombuffer(data[8:],dtype='>i4').reshape(-1,2)
        assert n==100000 and len(edges)==m and (edges[:,0]<edges[:,1]).all() and edges.min()>=0 and edges.max()<n
        assert len(np.unique(edges[:,0].astype('int64')*n+edges[:,1]))==m
        degree=np.bincount(edges.ravel(),minlength=n);a=audit.set_index('graph').loc[g]
        assert abs(degree.mean()-a.meanDegree)<1e-10
        adjacent=[[] for _ in range(n)]
        for u,w in edges:adjacent[u].append(w);adjacent[w].append(u)
        labels=np.full(n,-1,dtype='int32');sizes=[]
        for u in range(n):
            if labels[u]>=0:continue
            queue=[u];labels[u]=len(sizes)
            for w in queue:
                for v in adjacent[w]:
                    if labels[v]<0:labels[v]=len(sizes);queue.append(v)
            sizes.append(len(queue))
        assert max(sizes)==a.giantSize and len(sizes)==a.components
        np.savez_compressed(OUT/f'{g}_components.npz',labels=labels,sizes=np.array(sizes))
    audit.to_csv(OUT/'network_audit.csv',index=False)
    run(['java','-cp',CP,'ExportComparisonObservers',OUT],'placements.log')
    for g in GRAPHS:
        for phi in PHIS:
            mask=np.fromfile(OUT/f'observers/{g}_{round(phi*10)}.bin',dtype='u1')
            assert len(mask)==100000 and mask.sum()==round(100000*phi)
            if phi in [.1,.3,.5]:assert (OUT/f'observers/{g}_{round(phi*10)}.bin').read_bytes()==(OLD/f'observers/{g}_{round(phi*10)}.bin').read_bytes()
    full=plan();full.to_csv(OUT/'plan_all.csv',index=False)
    old_hash=json.loads((OLD/'raw_sha256.json').read_text());assert len(old_hash)==28000
    cache=OUT/'points_r100';cache.mkdir(exist_ok=True)
    reused={}
    for i,row in enumerate(full[full.phi.isin([0,.1,.3,.5])].itertuples()):
        source=OLD/f'points_r100/{row.id}.csv.gz';assert sha(source)==old_hash[source.name]
        target=cache/source.name
        if not target.exists():target.symlink_to(source)
        assert target.resolve()==source.resolve()
        reused[row.id]=dict(source=str(source),sha256=old_hash[source.name])
        if i%5000==0:status('audit_reused_original_data',verified=i,total=28000)
    assert len(reused)==28000
    write('reused_provenance.json',reused)
    write('graph_sha256.json',cfg['graph_sha256'])
    write('observer_sha256.json',{p.name:sha(p) for p in (OUT/'observers').glob('*.bin')})
    archive=OUT/'previous_small_scale_pdfs';archive.mkdir(exist_ok=True)
    for name in ['P_phi_SIR_SPIR_report_ja.pdf','P_phi_read_this_first_ja.pdf']:
        source=PUBLISH/name
        if not (archive/name).exists():shutil.copy2(source,archive/name)
    for name in ['FINALIZED.json','summary_pdf_metadata.json','P_phi_SIR_SPIR_report_ja_metadata.json']:
        if (PUBLISH/name).exists() and not (archive/name).exists():shutil.copy2(PUBLISH/name,archive/name)
    write('PREPARED.json',dict(time=now(),N=100000,initial=100,runs=100,conditions=78400,reused_conditions=28000,
          new_conditions=50400,kernel_unchanged=True,original_graphs_verified=True,original_observer_masks_verified=True,
          successful_small_validation=str(small/'FINALIZED.json')))


def launch_java(plan_name,runs,parallelism=8):
    args=['java','-Xmx2g','-cp',CP,'observermodel.comparison.OriginalScalePhasePlaneMain',f'--out={OUT}',
          f'--plan={OUT}/{plan_name}.csv',f'--runs={runs}','--initial=100',f'--parallelism={parallelism}']
    with (OUT/f'{plan_name}_r{runs}.log').open('a') as log:
        process=subprocess.Popen(args,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        while process.poll() is None:
            count=sum(1 for _ in (OUT/f'points_r{runs}').glob('*.csv.gz'))
            status('production' if runs==100 else 'compatibility_smoke',completed_conditions=count,
                   total_conditions=78400 if runs==100 else len(pd.read_csv(OUT/f'{plan_name}.csv')),
                   reused_conditions=28000 if runs==100 else 0,new_completed_conditions=max(0,count-28000) if runs==100 else count,
                   runs_per_condition=runs,N=100000,initial=100,pid=process.pid)
            time.sleep(30)
        if process.returncode:raise RuntimeError(f'Java exit {process.returncode}: {plan_name}_r{runs}.log')


def smoke():
    if (OUT/'SMOKE_VERIFIED.json').exists():return
    d=plan();q=d[((d.phi.isin([.2,.9]))&d.P.isin([0,.5,.99])&((d.model=='SIR')|((d.lambdaRatio==1)&(d.muRatio==1))))|
          ((d.phi==.3)&(d.policy=='QUARANTINE')&d.P.isin([0,.5,.99])&((d.model=='SIR')|((d.lambdaRatio==1)&(d.muRatio==1))))]
    q.to_csv(OUT/'plan_smoke.csv',index=False);assert len(q)==168
    write('smoke_before_run.json',dict(time=now(),conditions=len(q),runs=3,plan_sha256=sha(OUT/'plan_smoke.csv')))
    launch_java('plan_smoke',3,parallelism=2)
    data=verify('plan_smoke',3)
    matched=0
    for r in q[q.phi==.3].itertuples():
        a=pd.read_csv(OUT/f'points_r3/{r.id}.csv.gz',dtype={'initialNodes':str})
        b=pd.read_csv(OLD/f'points_r100/{r.id}.csv.gz',dtype={'initialNodes':str}).iloc[:3].reset_index(drop=True)
        assert a.equals(b),r.id;matched+=3
    write('SMOKE_VERIFIED.json',dict(time=now(),complete=True,conditions=168,trial_executions=504,
           known_original_trials_bitwise_reproduced=matched,new_phi_checks=[.2,.9],production_trials_mixed=False))


def verify(plan_name,runs):
    target=OUT/f'{plan_name}_VERIFIED.json'
    if target.exists():return pd.read_csv(OUT/('results.csv' if runs==100 else 'smoke_results.csv'))
    expected=pd.read_csv(OUT/f'{plan_name}.csv');d=pd.read_csv(OUT/f'summary_{plan_name}_r{runs}.csv')
    assert len(d)==len(expected) and set(d.id)==set(expected.id)
    assert d.N.eq(100000).all() and d.initial.eq(100).all() and d.runs.eq(runs).all()
    for column in ['graph','phi','policy','model','lambdaRatio','muRatio','P']:
        actual=d.set_index('id').loc[expected.id,column].to_numpy();wanted=expected[column].to_numpy()
        assert (np.allclose(actual,wanted,rtol=0,atol=1e-12) if np.issubdtype(actual.dtype,np.number) else np.array_equal(actual,wanted)),column
    comps={g:np.load(OUT/f'{g}_components.npz') for g in GRAPHS}
    masks={(g,phi):np.fromfile(OUT/f'observers/{g}_{round(phi*10)}.bin',dtype='u1') for g in GRAPHS for phi in PHIS}
    rows=[];hashes={};last_group=None;seed_cache={}
    for i,r in enumerate(d.itertuples()):
        key=(r.graph,r.phi)
        if key!=last_group:seed_cache={};last_group=key
        path=OUT/f'points_r{runs}/{r.id}.csv.gz';raw=pd.read_csv(path,dtype={'initialNodes':str})
        assert len(raw)==runs and raw.run.tolist()==list(range(runs)) and raw.randomSeed.nunique()==runs
        assert (raw.recovered==100+raw.transmissions).all() and raw.recovered.between(100,100000).all()
        assert (raw.selfDetections==raw.infectedObservers).all() and (raw.activated>=raw.infectedObservers).all()
        assert (raw.activated<=round(r.phi*100000)).all()
        if r.model=='SIR':assert raw.infectedObservers.eq(0).all()
        if r.P==0:assert raw.recovered.eq(100).all()
        if r.policy=='ADVICE':assert (raw.quarantined==raw.activated).all()
        else:assert raw.warned.eq(0).all()
        if r.phi==0:assert raw[['infectedObservers','detections','quarantined','warned']].eq(0).all().all() and pd.isna(r.infectedObserverFraction)
        else:assert abs(raw.infectedObservers.mean()/(r.phi*100000)-r.infectedObserverFraction)<1e-10
        p=r.lambda2/(1+r.lambda2) if r.model=='SIR' else 1-r.mu1/(r.mu1+r.lambda1)*r.mu2/(r.mu2+r.lambda2)
        assert abs(p-r.P)<1e-9
        if r.model=='SPIR':
            assert abs(r.mu1/r.mu2-r.muRatio)<1e-9
            if r.P:assert abs(r.lambda1/r.lambda2-r.lambdaRatio)<1e-9
        values=raw.recovered.to_numpy()/100000;half=1.96*values.std(ddof=1)/np.sqrt(runs)
        assert abs(values.mean()-r.meanRinf)<1e-10 and abs(values.std(ddof=1)-r.sdRinf)<1e-10
        assert abs(max(0,values.mean()-half)-r.ci95Lower)<1e-10 and abs(min(1,values.mean()+half)-r.ci95Upper)<1e-10
        sig=raw[['randomSeed','initialNodes']].to_numpy()
        if r.P in seed_cache:assert np.array_equal(sig,seed_cache[r.P])
        else:
            mask=masks[r.graph,r.phi];a=comps[r.graph]
            for sample in raw.itertuples():
                nodes=np.fromstring(sample.initialNodes,sep=';',dtype=int)
                assert len(nodes)==len(np.unique(nodes))==100 and nodes.min()>=0 and nodes.max()<100000
                assert not mask[nodes].any() and sample.recovered<=a['sizes'][np.unique(a['labels'][nodes])].sum()
            seed_cache[r.P]=sig
        for threshold in [.01,.05,.10]:
            chosen=values>=threshold
            if threshold==.01:
                assert abs(chosen.mean()-r.majorProbability)<1e-10
                if chosen.any():assert abs(values[chosen].mean()-r.meanRinfGivenMajor)<1e-10
        result=r._asdict();result.pop('Index',None)
        for threshold,col in [(.01,'major1'),(.05,'major5'),(.10,'major10')]:result[col]=float(np.mean(values>=threshold))
        selected=values>=.05;result['conditionalR5']=float(values[selected].mean()) if selected.any() else np.nan
        result.update(graphs=1,rule='include');rows.append(result);hashes[path.name]=sha(path)
        if i%2000==0:status('verify_production' if runs==100 else 'verify_smoke',verified_conditions=i,total_conditions=len(d),N=100000)
    for name,h in json.loads((OUT/'graph_sha256.json').read_text()).items():assert sha(OUT/f'networks/{name}.bin')==h
    for name,h in json.loads((OUT/'observer_sha256.json').read_text()).items():assert sha(OUT/f'observers/{name}')==h
    for name,h in json.loads((OUT/'source_manifest.json').read_text()).items():assert sha(OUT/'source_snapshot'/name)==h
    for name,h in json.loads((OUT/'class_manifest.json').read_text()).items():assert sha(OUT/'classes'/name)==h
    assert sha(ROOT/'notebooks/IncludeTriggerSimulator.java')==sha(OUT/'source_snapshot/IncludeTriggerSimulator.java')
    result=pd.DataFrame(rows);result.to_csv(OUT/('results.csv' if runs==100 else 'smoke_results.csv'),index=False)
    write(f'{plan_name}_raw_sha256.json',hashes)
    write(target.name,dict(time=now(),complete=True,conditions=len(d),trials=len(d)*runs,N=100000,initial=100,runs=runs,
           all_raw_verified=True,graph_source_masks_verified=True,paired_seeds_verified=True))
    return result


def publish():
    names=['P_phi_SIR_SPIR_report_ja.pdf','P_phi_read_this_first_ja.pdf']
    manifest={}
    # Both are fully generated and checked before either original path is replaced.
    for name in names:
        assert pdf_count(OUT/name)>0
        manifest[name]=dict(source=str(OUT/name),published=str(PUBLISH/name),pages=pdf_count(OUT/name),sha256=sha(OUT/name))
        shutil.copy2(OUT/name,PUBLISH/(name+'.original_scale.tmp'))
    for name in names:(PUBLISH/(name+'.original_scale.tmp')).replace(PUBLISH/name)
    write('PUBLISHED.json',dict(time=now(),complete=True,artifacts=manifest,N=100000,initial=100,runs=100,
          conditions=78400,reused_conditions=28000,new_conditions=50400))
    marker=dict(time=now(),source=str(OUT),artifacts=manifest,N=100000,initial=100,runs=100,
           note='Original-scale production replaces prior small-scale display PDFs; old small-scale FINALIZED records describe archived pilot artifacts.')
    (PUBLISH/'CURRENT_ORIGINAL_SCALE_ARTIFACTS.json').write_text(json.dumps(marker,ensure_ascii=False,indent=2)+'\n')


def main():
    os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
    prepare();smoke()
    if not (OUT/'plan_all_VERIFIED.json').exists():launch_java('plan_all',100,parallelism=8)
    results=verify('plan_all',100)
    status('render_original_scale_pdf',N=100000,conditions=len(results))
    import importlib.util
    path=OUT/'source_snapshot/notebooks/original_scale_phase_report.py'
    spec=importlib.util.spec_from_file_location('original_scale_phase_report_snapshot',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    module.report(results)
    publish();status('complete',N=100000,initial=100,runs=100,conditions=78400,
            overwritten_pdfs=[str(PUBLISH/'P_phi_SIR_SPIR_report_ja.pdf'),str(PUBLISH/'P_phi_read_this_first_ja.pdf')])


if __name__=='__main__':
    import sys
    sys.modules['original_scale_phase_plane']=sys.modules[__name__]
    try:main()
    except BaseException as error:
        OUT.mkdir(exist_ok=True);(OUT/'ERROR.txt').write_text(traceback.format_exc());status('failed',error=str(error));raise
