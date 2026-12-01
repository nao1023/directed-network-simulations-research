"""Explicit adaptive confirmation that spreading can persist with both lambdas positive."""
import json
import pandas as pd
from run_transition_fixedP_pilot import OUT, now, write, plan, simulate, summarize, sha

selected=json.loads((OUT/'selected_fixed_points.json').read_text())['points']
write('interior_confirmation_prediction.json',dict(recorded_at=now(),stage='adaptive after original full pilot',
    rationale='Original preregistered N8000 check included f=1 and .5. Need interior SPIR with both lambda1>0 and lambda2>0.',
    condition='both fixed points, N8000, f=.9, mu1=.01,1,100; 3graphs100runs; no extra parameter search',
    prediction='At phi=.5 P=.55, some nonzero-lambda2 SPIR conditions may retain more large outbreaks than SIR; phi=.3 P=.35 may remain suppressed. No certainty assumed.'))
points=[(8000,z['phi'],z['P'],'SPIR',m,.9) for z in selected for m in [.01,1,100]]
plan('interior_size_check',points);simulate('interior_size_check')
d=pd.concat([pd.read_csv(p) for p in OUT.glob('*_raw.csv')],ignore_index=True)
summarize(d).to_csv(OUT/'summary.csv',index=False)
summarize(d,True).to_csv(OUT/'summary_by_graph.csv',index=False)
old=json.loads((OUT/'SIMULATION_COMPLETE.json').read_text())
old.update(completed_at=now(),production_runs=len(d),additional_phase='interior_size_check; adaptive prediction saved before runs',
           raw_sha256={p.name:sha(p) for p in OUT.glob('*_raw.csv')})
write('SIMULATION_COMPLETE.json',old)
write('STATUS.json',dict(updated_at=now(),stage='simulations complete',production_runs=len(d),activity='ready for report'))
print('TOTAL PRODUCTION',len(d),flush=True)
