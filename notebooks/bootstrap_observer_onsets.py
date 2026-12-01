"""Paired per-P bootstrap of finite-size mean-R=1% crossings; fixed graph/placement."""
from pathlib import Path
import numpy as np
import pandas as pd

out=Path('out/observer_escape_diagnostics_n10000')
raw=pd.read_csv(out/'raw_runs.csv.gz',usecols=['networkType','phi','P','model','mu1','condition','run','recoveredCount'])
raw=raw[raw.condition.eq('NORMAL')]
models=[('SIR',1.),('SPIR',.25),('SPIR',.5),('SPIR',1.),('SPIR',1.5)]
rng=np.random.default_rng(20261027)
replicates=1000
rows=[]

def crossing(p,curves):
    # curves: replicate x model x P; return one first crossing per replicate/model.
    result=np.full(curves.shape[:2],np.nan)
    for index in range(1,len(p)):
        hit=np.isnan(result)&(curves[:,:,index]>=.01)&(curves[:,:,index-1]<.01)
        den=curves[:,:,index]-curves[:,:,index-1]
        estimate=p[index-1]+(p[index]-p[index-1])*(.01-curves[:,:,index-1])/np.where(den==0,np.nan,den)
        result[hit]=estimate[hit]
    return result

for (net,phi),g in raw.groupby(['networkType','phi']):
    ps=np.sort(g.P.unique())
    boot=np.empty((replicates,5,len(ps)))
    measured=np.empty((1,5,len(ps)))
    for pi,p in enumerate(ps):
        x=g[g.P.eq(p)]
        cases=np.array([x[x.model.eq(model)&x.mu1.eq(mu)].sort_values('run').recoveredCount.to_numpy()/10000
                        for model,mu in models])
        assert cases.shape==(5,1000)
        indices=rng.integers(0,1000,size=(replicates,1000))
        boot[:,:,pi]=cases[:,indices].mean(axis=2).T
        measured[0,:,pi]=cases.mean(axis=1)
    pc=crossing(ps,boot);point=crossing(ps,measured)[0]
    assert np.isfinite(pc).all()
    for j,(model,mu) in enumerate(models):
        lower,upper=np.quantile(pc[:,j],[.025,.975])
        dl,du=np.quantile(pc[:,j]-pc[:,0],[.025,.975])
        rows.append(dict(networkType=net,phi=phi,model=model,mu1=mu,P_meanR_0_01=point[j],
                         bootstrap95Lower=lower,bootstrap95Upper=upper,
                         deltaFromSir=point[j]-point[0],delta95Lower=dl,delta95Upper=du,
                         bootstrapReplicates=replicates))
result=pd.DataFrame(rows)
result.to_csv(out/'onset_bootstrap.csv',index=False)
print(result[result.networkType.eq('RR')].to_string(index=False))
