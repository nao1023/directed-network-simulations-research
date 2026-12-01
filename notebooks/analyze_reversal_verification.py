"""Complete-data audit and graph-level inference for preregistered SIR>SPIR replication."""
from pathlib import Path
from datetime import datetime
import json,hashlib,math
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/sir_greater_spir_verification_20261103'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wilson(k,n):
    x=k/n;den=1+1.96**2/n;c=(x+1.96**2/(2*n))/den
    h=1.96*np.sqrt(x*(1-x)/n+1.96**2/(4*n*n))/den
    return max(0,c-h),min(1,c+h)


def main():
    assert (OUT/'SIMULATION_COMPLETE').exists()
    plan=pd.read_csv(OUT/'plan.csv');assert len(plan)==440 and plan.runs.sum()==363200
    assert len(list((OUT/'points').glob('*.csv.gz')))==len(plan)
    for name,h in json.loads((OUT/'source_manifest.json').read_text()).items():
        assert sha(ROOT/name)==h and sha(OUT/'source_snapshot'/name)==h
    pre=json.loads((OUT/'PREPRODUCTION_VERIFIED.json').read_text())
    for name,h in pre['graph_sha256'].items():assert sha(OUT/'networks'/name)==h
    rows=[];samples={};fingerprints={};raw_hash={};masks={}
    for item in plan.itertuples():
        path=OUT/f'points/{item.id}.csv.gz';raw_hash[path.name]=sha(path)
        z=pd.read_csv(path,dtype={'initialNodes':str});assert len(z)==item.runs and z.run.tolist()==list(range(item.runs))
        assert (z.recovered==item.initial+z.transmissions).all() and z.recovered.between(item.initial,item.N).all()
        if item.intervention:
            assert (z.selfDetections==z.infectedObservers).all()
            if item.mode=='SIR_I':assert z.infectedObservers.eq(0).all()
        else:assert z.quarantined.eq(0).all() and z.detections.eq(0).all() and z.infectedObservers.eq(0).all()
        key=(item.N,item.graph,item.P,item.initial,item.intervention)
        fp=(hashlib.sha256(z.randomSeed.to_numpy().tobytes()).hexdigest(),hashlib.sha256('\n'.join(z.initialNodes).encode()).hexdigest())
        if key in fingerprints:assert fingerprints[key]==fp
        else:
            fingerprints[key]=fp
            if item.intervention:
                mk=(item.N,item.graph)
                if mk not in masks:masks[mk]=np.frombuffer((OUT/f'networks/obs_N{item.N}_g{item.graph}.bin').read_bytes(),dtype='u1')
                mask=masks[mk];assert mask.sum()==round(.3*item.N)
            for ids in z.initialNodes:
                nodes=np.array([int(x) for x in ids.split(';')]);assert len(nodes)==item.initial and len(np.unique(nodes))==item.initial
                assert (nodes>=0).all() and (nodes<item.N).all()
                if item.intervention:assert not mask[nodes].any()
        r=z.recovered.to_numpy();samples[item.id]=r
        row=dict(id=item.id,N=item.N,graph=item.graph,P=item.P,initial=item.initial,mode=item.mode,intervention=item.intervention,
                 runs=item.runs,meanR=r.mean(),meanFraction=r.mean()/item.N,sdR=r.std(ddof=1),medianR=float(np.median(r)),
                 q05=float(np.quantile(r,.05)),q25=float(np.quantile(r,.25)),q75=float(np.quantile(r,.75)),q95=float(np.quantile(r,.95)),
                 meanPeak=z.peak.mean()/item.N,meanDuration=z.duration.mean(),meanQuarantinedP=z.quarantinedP.mean(),
                 meanInfectedObservers=z.infectedObservers.mean(),infectedObserverFraction=z.infectedObservers.mean()/round(.3*item.N) if item.intervention else np.nan)
        for percent in [1,5,10]:
            big=r>=math.ceil(item.N*percent/100);k=int(big.sum());lo,hi=wilson(k,len(r))
            row.update({f'count{percent}':k,f'prob{percent}':k/len(r),f'lower{percent}':lo,f'upper{percent}':hi,
                        f'conditionalMean{percent}':r[big].mean()/item.N if k else np.nan})
        rows.append(row)
    frame=pd.DataFrame(rows);frame.to_csv(OUT/'summary_by_graph.csv',index=False)
    aggregate=[]
    group=['N','P','initial','mode','intervention']
    for key,z in frame.groupby(group):
        assert len(z)==8
        row=dict(zip(group,key));allr=np.concatenate([samples[i] for i in z.id]);n=int(row['N'])
        row.update(graphs=8,runs=int(z.runs.sum()),meanR=allr.mean(),meanFraction=allr.mean()/n,
                   graphMeanSD=z.meanFraction.std(ddof=1),graphMean99Half=3.5*z.meanFraction.std(ddof=1)/np.sqrt(8),
                   medianR=float(np.median(allr)),meanPeak=z.meanPeak.mean(),meanDuration=z.meanDuration.mean(),
                   meanQuarantinedP=z.meanQuarantinedP.mean(),infectedObserverFraction=z.infectedObserverFraction.mean())
        for percent in [1,5,10]:
            big=allr>=math.ceil(n*percent/100);k=int(big.sum());lo,hi=wilson(k,len(allr))
            row.update({f'count{percent}':k,f'prob{percent}':k/len(allr),f'lower{percent}':lo,f'upper{percent}':hi,
                        f'conditionalMean{percent}':allr[big].mean()/n if k else np.nan})
        aggregate.append(row)
    pd.DataFrame(aggregate).to_csv(OUT/'summary.csv',index=False)
    differences=[]
    for key,z in frame.groupby(['N','graph','P','initial','intervention']):
        bymode=z.set_index('mode');sir=bymode.loc['SIR_I'];a=samples[sir.id]
        for mode in ['SPIR_P','SPIR_I']:
            if mode not in bymode.index:continue
            b=samples[bymode.loc[mode].id];diff=(a-b)/int(key[0]);se=diff.std(ddof=1)/np.sqrt(len(diff))
            differences.append(dict(zip(['N','graph','P','initial','intervention'],key),mode=mode,runs=len(diff),
                difference=diff.mean(),pairedSE=se,pairedLower95=diff.mean()-1.96*se,pairedUpper95=diff.mean()+1.96*se,
                differenceProb1=sir.prob1-bymode.loc[mode].prob1,
                differenceConditional1=sir.conditionalMean1-bymode.loc[mode].conditionalMean1))
    dg=pd.DataFrame(differences);dg.to_csv(OUT/'paired_differences_by_graph.csv',index=False)
    di=[]
    for key,z in dg.groupby(['N','P','initial','intervention','mode']):
        assert len(z)==8;positive=int((z.difference>0).sum());half=3.5*z.difference.std(ddof=1)/np.sqrt(8)
        di.append(dict(zip(['N','P','initial','intervention','mode'],key),graphs=8,runs=int(z.runs.sum()),
            difference=z.difference.mean(),graphSD=z.difference.std(ddof=1),lower99=z.difference.mean()-half,upper99=z.difference.mean()+half,
            positiveGraphs=positive,graphSignTail=sum(math.comb(8,j) for j in range(positive,9))/256,
            differenceProb1=z.differenceProb1.mean(),differenceConditional1=z.differenceConditional1.mean()))
    delta=pd.DataFrame(di);delta.to_csv(OUT/'paired_differences.csv',index=False)
    primary=delta[(delta.N==100000)&(delta.initial==100)&delta.intervention&(delta['mode']=='SPIR_P')&delta.P.isin([.4,.5])].copy()
    assert len(primary)==2
    primary['signTailBonferroni2']=np.minimum(1,2*primary.graphSignTail)
    primary.to_csv(OUT/'primary_confirmatory_results.csv',index=False)
    exact=pd.read_csv(OUT/'exact_search.csv');assert len(exact)==360
    verification=dict(completed_at=datetime.now().astimezone().isoformat(),production_runs=int(plan.runs.sum()),conditions=len(plan),
        independent_graphs=24,graphs_per_size=8,runs_per_primary_graph=1000,
        exact_validation_cases=36,weighted_validation_runs=720000,thinning_validation_runs=480000,
        exact_search_cases=360,exact_search_positive_cases=int((exact.difference>1e-10).sum()),
        raw_sha256=raw_hash,graph_mask_sha256=pre['graph_sha256'],raw_accounting_verified=True,
        initial_eligibility_verified=True,matched_initial_nodes_across_modes=True,
        source_provenance_verified=True,primary_results=primary.to_dict('records'),
        inference='99% approximate t interval on eight independent graph effects; multiplier3.5 df7; sign tail tests graph positivity probability, not directly mean effect',
        mathematical_proof_of_reversal=False,mathematical_scope='No positive example in predeclared small exact search; simulations cannot establish universal or infinite-size theorem.')
    (OUT/'analysis_verification.json').write_text(json.dumps(verification,ensure_ascii=False,indent=2)+'\n')
    print(primary.to_string(index=False))


if __name__=='__main__':main()
