"""Read-only epidemic-data analysis and static graph audit; no new simulations."""
from pathlib import Path
import json,hashlib,struct
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'out/include_trigger_full_20261103/initial100'
OUT=ROOT/'out/graph_shape_interpretation_20261105'


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def crossing(p,y,level):
    p=np.asarray(p);y=np.asarray(y);ii=np.flatnonzero(y>=level)
    if not len(ii):return np.nan,np.nan,np.nan
    i=int(ii[0])
    if i==0:return p[0],p[0],p[0]
    return p[i-1]+(level-y[i-1])/(y[i]-y[i-1])*(p[i]-p[i-1]),p[i-1],p[i]


def main():
    OUT.mkdir(exist_ok=True)
    raw=pd.read_csv(SOURCE/'results.csv');d=raw[(raw.lambdaRatio==1)&(raw.muRatio==1)]
    assert len(d)==8000 and d.N.eq(100000).all() and d.initial.eq(100).all() and d.runs.eq(100).all()
    rows=[]
    for key,q in d.groupby(['graph','phi','policy','model']):
        q=q.sort_values('P')
        for level in [.005,.01,.05]:
            value,lo,hi=crossing(q.P,q.meanRinf,level)
            rows.append(dict(zip(['graph','phi','policy','model'],key))|dict(meanThreshold=level,onset=value,measuredLow=lo,measuredHigh=hi))
    pd.DataFrame(rows).to_csv(OUT/'operational_onsets.csv',index=False)
    d[d.P.isin([.3,.4,.5,.6,.7,.8,.9,.95,.99])].to_csv(OUT/'selected_measured_values.csv',index=False)
    stats=[];degree_bins=[];hashes={}
    for g in ['ER4','ER8','SF4','SF8']:
        file=SOURCE/f'networks/{g}.bin';hashes[str(file)]=sha(file)
        data=file.read_bytes();n,m=struct.unpack('>ii',data[:8]);e=np.frombuffer(data[8:],dtype='>i4').reshape(-1,2)
        assert n==100000 and len(e)==m and (e[:,0]<e[:,1]).all()
        degree=np.bincount(e.ravel(),minlength=n)
        for phi in [.1,.3,.5]:
            file=SOURCE/f'observers/{g}_{round(phi*10)}.bin';hashes[str(file)]=sha(file)
            obs=np.fromfile(file,dtype='u1').astype(bool);assert obs.sum()==round(n*phi)
            adjacent_o=np.zeros(n,dtype=bool)
            adjacent_o[e[obs[e[:,0]],1]]=True
            adjacent_o[e[obs[e[:,1]],0]]=True
            core=(~obs)&(~adjacent_o)
            assert obs.sum()+core.sum()+((~obs)&adjacent_o).sum()==n
            ce=e[core[e[:,0]]&core[e[:,1]]]
            cd=np.bincount(ce.ravel(),minlength=n)
            adjacent=[[] for _ in range(n)]
            for a,b in ce:adjacent[a].append(b);adjacent[b].append(a)
            seen=np.zeros(n,dtype=bool);sizes=[]
            for a in np.flatnonzero(core):
                if seen[a]:continue
                q=[a];seen[a]=True
                for b in q:
                    for c in adjacent[b]:
                        if not seen[c]:seen[c]=True;q.append(c)
                sizes.append(len(q))
            assert seen.sum()==core.sum()
            qq=1-phi
            mean_branch_est=float(np.mean(degree*(degree-1)*np.power(qq,np.maximum(degree-1,0)))/degree.mean())
            stats.append(dict(graph=g,phi=phi,N=n,coreNodes=int(core.sum()),coreFraction=core.mean(),
                coreGivenNonObserver=core.sum()/((~obs).sum()),coreGiantSize=max(sizes,default=0),coreGiantFraction=max(sizes,default=0)/n,
                coreMeanDegree=cd[core].mean() if core.any() else np.nan,
                coreMeanExcess=np.sum(cd*(cd-1))/cd.sum() if cd.sum() else np.nan,
                uncorrelatedBranchingApprox=mean_branch_est,
                note='Core means nonobserver with no observer neighbor. It is the possible transmission-source set for SIR model1, not the final infected set.'))
            for lo,hi in [(0,4),(4,8),(8,16),(16,32),(32,64),(64,128),(128,1000)]:
                eligible=(~obs)&(degree>=lo)&(degree<hi)
                degree_bins.append(dict(graph=g,phi=phi,degreeMin=lo,degreeMaxExclusive=hi,
                    nonObserverCount=int(eligible.sum()),coreCount=int((eligible&core).sum()),
                    coreFractionGivenNonObserverDegreeBin=(eligible&core).sum()/eligible.sum() if eligible.any() else np.nan))
    s=pd.DataFrame(stats);s.to_csv(OUT/'sir_model1_transmission_core.csv',index=False)
    pd.DataFrame(degree_bins).to_csv(OUT/'degree_bin_core_retention.csv',index=False)
    (OUT/'provenance.json').write_text(json.dumps(dict(source_csv=str(SOURCE/'results.csv'),source_csv_sha256=sha(SOURCE/'results.csv'),
         graph_mask_sha256=hashes,new_epidemic_trials=0,
         exact_model_statement='SIR model1: a newly infected nonobserver with any observer neighbor is immediately quarantined before another transmission. Core nodes cannot be quarantined by observers because they have no observer neighbor. Boundary nodes can be infected but never transmit onward.',
         approximation='(1-phi)^k assumes independently labeled observers; actual graph statistics use fixed saved masks. Branching estimates are locally tree-like, uncorrelated approximations and not measured finite-size onset thresholds.'),indent=2)+'\n')
    print(s[s.phi==.1][['graph','coreFraction','coreGiantFraction','coreMeanExcess','uncorrelatedBranchingApprox']].to_string(index=False))


if __name__=='__main__':main()
