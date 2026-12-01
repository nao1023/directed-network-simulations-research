"""Audit production-size algorithm agreement, retaining all recorded samples."""
from pathlib import Path
from datetime import datetime
import json,hashlib
import numpy as np
import pandas as pd

r=Path(__file__).resolve().parents[1]/'out/sir_greater_spir_verification_20261103'
d=pd.read_csv(r/'large_algorithm_crosscheck.csv',dtype={'weightedInitial':str,'thinningInitial':str})
assert len(d)==8000 and d.weightedInitial.eq(d.thinningInitial).all()
rows=[]
for (p,mode),a in d.groupby(['P','mode']):
    assert len(a)==2000 and a.run.tolist()==list(range(2000))
    diff=a.weightedRecovered-a.thinningRecovered;se=diff.std(ddof=1)/np.sqrt(len(diff))
    assert abs(diff.mean())<=6*se+1,(p,mode,diff.mean(),se)
    rows.append(dict(P=p,mode=mode,runs=2000,weightedMean=a.weightedRecovered.mean(),
        thinningMean=a.thinningRecovered.mean(),pairedDifference=diff.mean(),pairedSE=se,
        lower95=diff.mean()-1.96*se,upper95=diff.mean()+1.96*se))
pd.DataFrame(rows).to_csv(r/'large_crosscheck_summary.csv',index=False)
result=dict(checked_at=datetime.now().astimezone().isoformat(),N=100000,graph=0,initial=100,
    algorithm_pairs=8000,total_extra_epidemic_runs=16000,initial_ids_matched=True,all_four_cases_agree=True,
    raw_sha256=hashlib.sha256((r/'large_algorithm_crosscheck.csv').read_bytes()).hexdigest(),results=rows)
(r/'large_crosscheck_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(pd.DataFrame(rows).to_string(index=False))
