"""Audit already completed N100000 data as a separate fixed-density reference."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from phase_plane_study import ROOT,OUT,sha,write,crossing


def main():
    source=ROOT/'out/include_trigger_full_20261103/initial100'
    v=json.loads((source/'verification.json').read_text())
    assert v['complete'] and v['conditions']==28000 and v['raw_verified']
    assert (source/'COMPLETED.json').exists()
    assert sha(ROOT/'notebooks/IncludeTriggerSimulator.java')==sha(source/'source_snapshot/notebooks/IncludeTriggerSimulator.java')
    cfg=json.loads((source/'experiment.json').read_text())
    for g,h in cfg['graph_sha256'].items():assert sha(source/f'networks/{g}.bin')==h
    raw_hash=json.loads((source/'raw_sha256.json').read_text())
    d=pd.read_csv(source/'results.csv')
    d=d[(d.policy.isin(['NONE','QUARANTINE']))&(d.lambdaRatio==1)&(d.muRatio==1)]
    assert len(d)==3200
    rows=[]
    for r in d.itertuples():
        path=source/f'points_r100/{r.id}.csv.gz';assert sha(path)==raw_hash[path.name]
        raw=pd.read_csv(path);assert len(raw)==100 and raw.run.tolist()==list(range(100))
        assert r.N==100000 and r.initial==100 and r.runs==100
        assert (raw.recovered==100+raw.transmissions).all()
        if r.model=='SIR':assert raw.infectedObservers.eq(0).all()
        vals=raw.recovered.to_numpy()/r.N
        assert abs(vals.mean()-r.meanRinf)<1e-10
        p=r.lambda2/(1+r.lambda2) if r.model=='SIR' else 1-r.mu1/(r.mu1+r.lambda1)*r.mu2/(r.mu2+r.lambda2)
        assert abs(p-r.P)<1e-9
        rows.append(dict(N=r.N,graph=r.graph,phi=r.phi,P=r.P,model=r.model,initial=100,runs=100,graphs=1,
                         meanRinf=vals.mean(),major5=np.mean(vals>=.05),major1=np.mean(vals>=.01),
                         interpretation='previously completed fixed graph; initial density .1%; no new simulations'))
    result=pd.DataFrame(rows);result.to_csv(OUT/'existing_N100000_fixed_density.csv',index=False)
    boundaries=[]
    for (g,phi,model),q in result.groupby(['graph','phi','model']):
        q=q.sort_values('P')
        for metric,level in [('meanRinf',.01),('major5',.1)]:
            value,lo,hi,recross=crossing(q.P,q[metric],level)
            boundaries.append(dict(graph=g,phi=phi,model=model,metric=metric,estimate=value,bracketLow=lo,bracketHigh=hi,upwardCrossings=recross))
    pd.DataFrame(boundaries).to_csv(OUT/'existing_N100000_boundaries.csv',index=False)
    write('existing_large_reference_verification.json',dict(source=str(source),source_verification_sha256=sha(source/'verification.json'),
          source_kernel_verified=True,graph_hash_verified=True,raw_hash_verified=True,conditions=3200,
          reused_trials=320000,new_trials=0,independent_graphs_per_type=1,
          caveat='Fixed density only; one saved graph, not three-graph ensemble; do not pool as independent new samples'))
    print('Audited 320000 pre-existing trials; no new simulations')


if __name__=='__main__':main()
