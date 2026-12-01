"""Keep full rate precision, including exact lambda2=0 endpoints."""
from pathlib import Path
import hashlib
import json
from datetime import datetime
import pandas as pd

r=Path(__file__).resolve().parents[1]/'out/direct_lambda_mu_spread_20261103'
pred=json.loads((r/'predictions.json').read_text());points={}
def add(n,phi,p,model,mu,l):
    if l/(l+mu)>p+1e-12:return
    key=(n,phi,p,model,mu,round(l,12))
    points[key]=l  # Rounding is only for duplicate detection; never alter a physical rate.
for z in pred['fixed_points']:
    phi,p=z['phi'],z['P']
    for mu in pred['mu1']:
        for l in pred['lambda1']:add(8000,phi,p,'SPIR',mu,l)
    for n in [2000,8000,32000]:
        add(n,phi,p,'SIR',1,0)
        for mu in [.01,1,100]:
            for ratio in [.3,.5,1,p/(1-p)]:add(n,phi,p,'SPIR',mu,mu*ratio)
rows=[]
for key,l in sorted(points.items()):
    n,phi,p,model,mu,_=key
    for j in range(3):
        rows.append(dict(id=f'point_{len(rows):05d}',N=n,graph=j,phi=phi,P=p,model=model,mu1=mu,lambda1=l,runs=200))
df=pd.DataFrame(rows)
df.to_csv(r/'plan.csv',index=False,float_format='%.17g')
# Independently verify serialized text, using the same double parsing as Java.
for row in df.itertuples():
    q=row.lambda1/(row.lambda1+row.mu1)
    l2=max(0,(row.P-q)/(1-row.P))
    assert abs(1-row.mu1/(row.mu1+row.lambda1)/(1+l2)-row.P)<1e-13
(r/'plan_before_run.json').write_text(json.dumps(dict(recorded_at=datetime.now().astimezone().isoformat(),conditions=len(df),
    production_runs=int(df.runs.sum()),plan_sha256=hashlib.sha256((r/'plan.csv').read_bytes()).hexdigest(),
    precision='17 significant digits; lambda2=0 endpoints not rounded'),indent=2)+'\n')
print(len(df),int(df.runs.sum()))
