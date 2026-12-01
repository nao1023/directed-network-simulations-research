"""Exact rational finite-star counterexample; no stochastic data used to compute the sign."""
from fractions import Fraction as Q
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/sir_greater_spir_verification_20261103'
assert (OUT/'star_prediction.json').exists()
results=[];l=Q(1,3);P=Q(7,16)
for m,k in [(7,1),(13,6)]:
    F={};C={}
    for j in range(k,-1,-1):
        G=Q(1+j)/(l+1+j)
        F[j]=((k-j)*l*F.get(j+1,Q(0))+G+j)/((k-j+1)*l+1+j)
        C[j]=(k-j)*l*(1+C.get(j+1,Q(0)))/((k-j)*l+1+j)
    T=1-F[0];c=C[0]
    sir=1+(2*m*P+m*(m-1)*P*P)/(m+1)
    spir=(1+c+m*T+m*(1+P*(1+c+(m-1)*T)))/(m+1)
    diff=sir-spir
    assert diff==(m*(1+(m-1)*P)*(P-T)-c*(1+m*P))/(m+1)
    assert diff>0
    results.append(dict(m=m,k=k,N=m+k+1,phi=k/(m+k+1),meanDegree=2*(m+k)/(m+k+1),P=str(P),
        spirLambda=str(l),sirLambda='7/9',targetTransmission=str(T),expectedObserverInfections=str(c),
        exactSIR=str(sir),exactSPIR=str(spir),exactDifference=str(diff),floatSIR=float(sir),floatSPIR=float(spir),
        floatDifference=float(diff),positive=True,F={str(j):str(v) for j,v in F.items()},C={str(j):str(v) for j,v in C.items()}))
(OUT/'star_rational_proof.json').write_text(json.dumps(dict(method='exact rational arithmetic from finite Markov recurrences',results=results),ensure_ascii=False,indent=2)+'\n')
print(json.dumps(results,ensure_ascii=False,indent=2))
