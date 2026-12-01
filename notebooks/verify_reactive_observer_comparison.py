"""Check full coverage, probability matching and observer quarantine accounting."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', type=Path, default=Path('out/reactive_observer_sir_spir_n10000/results.csv'))
args = parser.parse_args()
d = pd.read_csv(args.input)
assert len(d) == 4095
assert not d.isna().any().any()
assert set(d.networkType) == {'ER', 'RR', 'BA'}
assert set(d.phi) == {.05, .1, .3}
assert d.N.eq(10000).all() and d.runs.eq(1000).all()
assert d.networkInstances.eq(1).all() and d.initialInfected.eq(1).all()
assert d.initialSeedPolicy.eq('NON_OBSERVER').all()
assert d.observerRule.eq('REACTIVE_SELF_PROTECTION_QUARANTINE_P_I').all()
keys = ['networkType', 'phi', 'model', 'mu1', 'mu2']
assert not d.duplicated(keys + ['P']).any()
assert len(d.groupby(keys)) == 45
for _, group in d.groupby(keys):
    assert np.allclose(group.P.sort_values().to_numpy(), np.arange(91)/100)
sir, spir = d[d.model.eq('SIR')], d[d.model.eq('SPIR')]
assert set(spir.mu1) == {.25, .5, 1., 1.5}
assert np.allclose(spir.mu1+spir.mu2, 2)
assert np.allclose(sir.P, sir['lambda']/(sir['lambda']+sir.mu2), atol=1e-10)
assert np.allclose(spir.P, 1-spir.mu1/(spir['lambda']+spir.mu1)*spir.mu2/(spir['lambda']+spir.mu2), atol=1e-10)
assert sir.meanRecoveredObserverFraction.eq(0).all()
assert sir.meanQuarantinedInfectedFraction.eq(0).all()
assert spir.meanRecoveredObserverFraction.gt(0).any()
assert spir.meanQuarantinedInfectedFraction.gt(0).any()
assert d.meanRinf.between(1/10000-1e-12, 1).all()
assert np.allclose(d.loc[d.P.eq(0), 'meanRinf'], 1/10000)
assert (d.meanRinf+d.meanImmunizedFraction <= 1+1e-10).all()
assert (d.meanQuarantinedInfectedFraction <= d.meanRinf+1e-10).all()
assert (d.meanRecoveredObserverFraction <= d.meanRinf+1e-10).all()
assert (d.meanRecoveredObserverFraction <= d.phi+1e-10).all()
assert d.meanActivatedObserverFraction.between(0, 1+1e-10).all()
assert (d.ci95Lower <= d.meanRinf).all() and (d.ci95Upper >= d.meanRinf).all()
for _, group in d.groupby('networkType'):
    assert group.networkSeed.nunique() == 1
for _, group in d.groupby(['networkType', 'phi']):
    assert group.observerSeed.nunique() == 1
summary = {
    'conditions': len(d), 'epidemic_runs': int(d.runs.sum()), 'nodes': 10000,
    'points_per_curve': 91, 'P_min': 0, 'P_max': .9, 'P_step': .01,
    'networks': ['ER', 'RR', 'BA'], 'observer_fractions': [.05, .1, .3],
    'mu1_values': [.25, .5, 1., 1.5], 'mu2_rule': '2-mu1',
    'quarantine_includes_presymptomatic_infected': True,
    'quarantined_infections_count_in_Rinf': True,
    'checks_passed': True,
    'results_sha256': hashlib.sha256(args.input.read_bytes()).hexdigest(),
}
(args.input.parent/'verification.json').write_text(json.dumps(summary, indent=2)+'\n')
selected = d[d.P.isin([.5, .8, .9])].copy()
selected[['networkType','phi','P','model','mu1','mu2','meanRinf',
          'meanQuarantinedInfectedFraction','meanRecoveredObserverFraction']].to_csv(
    args.input.parent/'selected_results.csv', index=False)
print(json.dumps(summary, indent=2))
print(d[d.P.eq(.9)].pivot(index=['networkType','phi'], columns=['model','mu1'], values='meanRinf').to_string())
