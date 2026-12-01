"""Audit post-primary causal diagnostics without changing the confirmatory results."""
from pathlib import Path
from datetime import datetime
import hashlib,json
import numpy as np
import pandas as pd

r=Path(__file__).resolve().parents[1]/'out/sir_greater_spir_verification_20261103'
assert (r/'MECHANISM_COMPLETE').exists()
v=pd.read_csv(r/'mechanism_validation.csv');assert len(v)==8
assert ((v.sampleMean-v.exactMean).abs()<=6*v.SE+.003).all()
pred=json.loads((r/'mechanism_prediction.json').read_text())
assert hashlib.sha256((r/'source_snapshot/notebooks/ReversalMechanism.java').read_bytes()).hexdigest()==pred['source_sha256']
plan=pd.read_csv(r/'plan.csv');rows=[];hashes={}
for graph in range(8):
    obs=np.frombuffer((r/f'networks/obs_N100000_g{graph}.bin').read_bytes(),dtype='u1')
    for p in [.4,.5]:
        for initial in [1,100]:
            matched=plan[(plan.N==100000)&(plan.graph==graph)&(plan.P==p)&(plan.initial==initial)&plan.intervention]
            sir=pd.read_csv(r/f'points/{matched[matched["mode"]=="SIR_I"].id.iloc[0]}.csv.gz',dtype={'initialNodes':str})
            full=pd.read_csv(r/f'points/{matched[matched["mode"]=="SPIR_P"].id.iloc[0]}.csv.gz',dtype={'initialNodes':str})
            for rule in [0,1,2]:
                if rule==0:d=full
                else:
                    path=r/f'mechanism_points/r{rule}_g{graph}_P{p}_k{initial}.csv.gz';hashes[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
                    d=pd.read_csv(path,dtype={'initialNodes':str});assert len(d)==1000 and d.run.tolist()==list(range(1000))
                    assert d.initialNodes.equals(full.initialNodes) and d.randomSeed.equals(full.randomSeed)
                    assert d.recovered.between(initial,100000).all()
                    if rule==1:assert d.selfDetections.eq(0).all()
                    else:assert (d.selfDetections<=d.infectedObservers).all()
                diff=(sir.recovered-d.recovered)/100000;activation=(d.recovered-full.recovered)/100000
                rows.append(dict(graph=graph,P=p,initial=initial,rule=rule,runs=1000,meanR=d.recovered.mean(),
                    prob1=(d.recovered>=1000).mean(),selfMean=d.selfDetections.mean(),infectedObsMean=d.infectedObservers.mean(),
                    selfPerInfectedObserver=d.selfDetections.sum()/d.infectedObservers.sum() if d.infectedObservers.sum() else np.nan,
                    SIRminusSPIR=diff.mean(),pairedSE=diff.std(ddof=1)/np.sqrt(1000),changeFromFull=activation.mean()))
g=pd.DataFrame(rows);g.to_csv(r/'mechanism_summary_by_graph.csv',index=False)
summary=[]
for (p,initial,rule),z in g.groupby(['P','initial','rule']):
    half=3.5*z.SIRminusSPIR.std(ddof=1)/np.sqrt(8)
    summary.append(dict(P=p,initial=initial,rule=rule,graphs=8,runs=8000,meanR=z.meanR.mean(),prob1=z.prob1.mean(),
        selfMean=z.selfMean.mean(),infectedObsMean=z.infectedObsMean.mean(),SIRminusSPIR=z.SIRminusSPIR.mean(),
        lower99=z.SIRminusSPIR.mean()-half,upper99=z.SIRminusSPIR.mean()+half,
        positiveGraphs=int((z.SIRminusSPIR>0).sum()),changeFromFull=z.changeFromFull.mean()))
s=pd.DataFrame(summary);s.to_csv(r/'mechanism_summary.csv',index=False)
result=dict(checked_at=datetime.now().astimezone().isoformat(),diagnostic_runs=64000,validation_runs=160000,
    initial_ids_verified=True,rule_cases=8,source_sha256=pred['source_sha256'],raw_sha256=hashes,
    original_model_unchanged=True,interpretation='post-primary diagnostic interventions; no universal or infinite-size theorem',results=s.to_dict('records'))
(r/'mechanism_verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(s.to_string(index=False))
