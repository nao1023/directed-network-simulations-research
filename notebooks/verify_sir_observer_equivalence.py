"""Validate and summarize the four-condition SIR observer audit CSV."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='out/sir_observer_p_corrected/results.csv')
args = parser.parse_args()
path = Path(args.input)
data = pd.read_csv(path)
conditions = ['SIR_OBSERVER_PROTECTED', 'SIR_OBSERVER_INFECTABLE',
              'LEGACY_INFECTABLE', 'INFECTABLE_COMMON_SEEDS']
assert len(data) == 1200
assert not data.isna().any().any()
assert data.N.eq(10000).all() and data.runs.eq(1000).all()
assert data.phi.eq(.10).all() and data.mu.eq(1).all()
assert np.allclose(data.P, data['lambda']/(data['lambda']+data.mu), atol=1e-11)
assert data.meanRinf.between(0, 1).all()
assert set(data.condition) == set(conditions)
assert set(data.networkType) == {'ER', 'RR', 'BA'}
assert not data.duplicated(['networkType', 'condition', 'P']).any()
for _, group in data.groupby(['networkType', 'condition']):
    assert np.allclose(group.P.sort_values(), np.arange(100)/100)
keys = ['networkType', 'P']
a = data[data.condition.eq(conditions[0])].set_index(keys).sort_index()
b = data[data.condition.eq(conditions[1])].set_index(keys).sort_index()
metrics = ['meanRinf', 'sdRinf', 'meanDuration', 'meanActivatedObserverFraction']
max_diffs = {}
for metric in metrics:
    assert np.array_equal(a[metric].to_numpy(), b[metric].to_numpy()), metric
    max_diffs[metric] = float((a[metric]-b[metric]).abs().max())
summary = {
    'rows': len(data), 'epidemic_runs': int(data.runs.sum()),
    'matched_network_probability_points': len(a),
    'max_absolute_differences': max_diffs,
    'note': 'Immunized counts differ because reactive self-protection counts immunized observers.'
}
(path.parent/'verification.json').write_text(json.dumps(summary, indent=2)+'\n')
comparison = data.pivot(index=keys, columns='condition', values='meanRinf')
comparison['delta_self_protection'] = comparison.INFECTABLE_COMMON_SEEDS-comparison.SIR_OBSERVER_INFECTABLE
comparison['delta_seed_eligibility'] = comparison.LEGACY_INFECTABLE-comparison.INFECTABLE_COMMON_SEEDS
comparison.to_csv(path.parent/'audit_comparison.csv')
print(json.dumps(summary, indent=2))
print(comparison.loc[(slice(None), [.5, .9, .99]), :].to_string())
