"""Sequential preregistered screening, fixed-P scan, refinement and finite-size check."""
from pathlib import Path
from datetime import datetime
import hashlib
import json
import subprocess
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/transition_fixedP_pilot_20261031'
MU=[.01,.03,.1,.3,1,3,10,30,100]
FS=[0,.1,.25,.5,.75,.9,1]


def now():return datetime.now().astimezone().isoformat()
def write(name,obj):(OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def plan(stage,points):
    rows=[]
    for n,phi,p,model,m,f in points:
        for graph in range(3):
            rows.append(dict(id=f'{stage}_{len(rows):04d}',N=n,graph=graph,phi=phi,P=round(p,6),model=model,mu1=m,f=round(f,6),runs=100))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/f'{stage}.csv',index=False)
    write(stage+'_before_run.json',dict(recorded_at=now(),plan_sha256=sha(OUT/f'{stage}.csv'),conditions=len(df),runs=int(df.runs.sum()),selection_rule='predictions.json',points=points))
    return df
def simulate(stage):
    write('STATUS.json',dict(updated_at=now(),stage=stage,activity='simulation'))
    args=['java','-Xmx1g','-cp',str(OUT/'classes')+':'+str(ROOT/'app/build/classes/java/main'),
          'observermodel.comparison.TransitionSmallStudy',str(OUT),'run',str(OUT/f'{stage}.csv')]
    with (OUT/f'{stage}.log').open('w') as log:subprocess.run(args,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
    d=pd.read_csv(OUT/f'{stage}_raw.csv');p=pd.read_csv(OUT/f'{stage}.csv')
    assert len(d)==p.runs.sum() and d.groupby('id').size().eq(100).all()
    assert (d.recovered+d.Sfinal+d.Pfinal+d.Ifinal==d.N).all()
    assert (d.Pfinal==0).all() and (d.Ifinal==0).all()
    assert (d.selfDetections==d.infectedObservers).all()
    assert d.loc[d.model=='SIR','infectedObservers'].eq(0).all()
    assert (d.recovered>=1).all() and (d.recovered<=d.N).all()
    observed=pd.read_csv(OUT/'network_audit.csv')
    for (n,j,phi),group in d.groupby(['N','graph','phi']):
        obs=np.frombuffer((OUT/f'networks/obs_N{n}_g{j}_f{phi}.bin').read_bytes(),dtype='u1')
        assert len(obs)==n and obs.sum()==round(n*phi)
        assert not obs[group.initialNode.to_numpy()].any()
    recon=1-d.mu1/(d.mu1+d.lambda1)*d.mu2/(d.mu2+d.lambda2)
    assert np.max(abs(recon-d.P))<1e-9
    assert d.groupby(['N','graph','phi','P','run']).initialNode.nunique().max()==1
    return d
def summarize(d,graph=False):
    keys=['N','phi','P','model','mu1','f']+(['graph'] if graph else [])
    rows=[]
    for key,z in d.groupby(keys):
        n=int(z.N.iloc[0]);k=(z.recovered>=np.ceil(.05*n)).sum();count=len(z);pr=k/count
        den=1+1.96**2/count;center=(pr+1.96**2/(2*count))/den
        half=1.96*np.sqrt(pr*(1-pr)/count+1.96**2/(4*count**2))/den
        row=dict(zip(keys,key));row.update(runs=count,meanR=z.recovered.mean(),meanFraction=z.recovered.mean()/n,
            sdR=z.recovered.std(ddof=1),seR=z.recovered.std(ddof=1)/np.sqrt(count),large1=(z.recovered>=np.ceil(.01*n)).mean(),
            large5=pr,lower5=max(0,center-half),upper5=min(1,center+half),large10=(z.recovered>=np.ceil(.1*n)).mean())
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    assert (OUT/'VALIDATED').exists()
    exact=pd.read_csv(OUT/'weighted_validation.csv');assert len(exact)==26
    assert ((exact.sampleMean-exact.exactMean).abs()<=6*exact.standardError+.003).all()
    for p,z in exact[(exact.model=='SPIR')&(exact.f==1)].groupby('P'):
        assert z.exactMean.max()-z.exactMean.min()<1e-10
    for name,digest in json.loads((OUT/'source_manifest.json').read_text()).items():
        assert sha(ROOT/name)==digest and sha(OUT/'source_snapshot'/name)==digest
    before=plan('baseline',[(2000,phi,round(.2+.05*i,2),'SIR',1,0) for phi in [.1,.3,.5] for i in range(16)])
    baseline=simulate('baseline');b=summarize(baseline);b.to_csv(OUT/'baseline_summary.csv',index=False)
    points=[]
    for phi in [.3,.5]:
        z=b[b.phi==phi].sort_values('P');cross=z[z.large5>=.1]
        hi=round(float(cross.P.iloc[0]),2) if len(cross) else .95;lo=max(.2,round(hi-.05,2))
        existing=set(z.P.round(6))
        points += [(2000,phi,round(p,2),'SIR',1,0) for p in np.arange(lo+.01,hi,.01) if round(p,6) not in existing]
    plan('sir_refine',points);refined=simulate('sir_refine')
    sir=pd.concat([baseline,refined],ignore_index=True);s=summarize(sir);s.to_csv(OUT/'sir_summary.csv',index=False)
    selected=[]
    for phi in [.3,.5]:
        z=s[(s.phi==phi)&(s.P<=.800001)&(s.upper5<=.05)&(s.meanFraction<=.01)].sort_values('P')
        if not len(z):raise RuntimeError(f'No preregistered suppressed SIR point for phi={phi}')
        row=z.iloc[-1];selected.append(dict(phi=phi,P=float(row.P),SIR_meanFraction=float(row.meanFraction),SIR_large5=float(row.large5),SIR_upper5=float(row.upper5)))
    write('selected_fixed_points.json',dict(recorded_at=now(),rule='largest measured P<=.8 with SIR Wilson upper5<=.05 and meanFraction<=.01',points=selected))
    points=[(2000,z['phi'],z['P'],'SPIR',m,f) for z in selected for m in MU for f in FS]
    plan('spir_scan',points);spir=simulate('spir_scan');t=summarize(spir);t.to_csv(OUT/'spir_scan_summary.csv',index=False)
    points=[]
    for z in selected:
        for m in [.01,1,100]:
            a=t[(t.phi==z['phi'])&(t.P==z['P'])&(t.mu1==m)].sort_values('f');cross=a[a.large5>=.1]
            if not len(cross):continue
            hi=float(cross.f.iloc[0]);idx=FS.index(hi);lo=FS[idx-1] if idx else 0;hi=hi if idx else .1
            for f in np.linspace(lo,hi,6)[1:-1]:
                if not any(abs(f-old)<1e-6 for old in FS):points.append((2000,z['phi'],z['P'],'SPIR',m,round(f,6)))
    fine=pd.DataFrame()
    if points:
        plan('spir_refine',points);fine=simulate('spir_refine')
    points=[]
    for z in selected:
        points.append((8000,z['phi'],z['P'],'SIR',1,0))
        points += [(8000,z['phi'],z['P'],'SPIR',m,f) for m,f in [(.01,1),(1,1),(100,1),(1,.5)]]
    plan('size_check',points);large=simulate('size_check')
    all_data=pd.concat([sir,spir,fine,large],ignore_index=True)
    summarize(all_data).to_csv(OUT/'summary.csv',index=False)
    summarize(all_data,True).to_csv(OUT/'summary_by_graph.csv',index=False)
    write('SIMULATION_COMPLETE.json',dict(completed_at=now(),production_runs=len(all_data),fixed_points=selected,
        stages=[p.stem for p in OUT.glob('*_raw.csv')],validation_runs=260000,
        raw_sha256={p.name:sha(p) for p in OUT.glob('*_raw.csv')},graph_sha256={p.name:sha(p) for p in (OUT/'networks').glob('*.bin')},
        observer_masks_sha256={p.name:sha(p) for p in (OUT/'networks').glob('obs_*.bin')}))
    write('STATUS.json',dict(updated_at=now(),stage='simulations complete',production_runs=len(all_data),activity='ready for report'))
    print(json.dumps(selected,ensure_ascii=False,indent=2));print('PRODUCTION RUNS',len(all_data),flush=True)


if __name__=='__main__':
    try:main()
    except Exception as e:
        write('STATUS.json',dict(updated_at=now(),stage='failed',error=repr(e)))
        raise
