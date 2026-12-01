"""Plot SIR final size versus P=lambda/(lambda+mu), including conditional 95% CIs."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='out/sir_observer_p_corrected/results.csv')
parser.add_argument('--output', default='out/sir_observer_p_corrected/rinf_vs_p.png')
parser.add_argument('--audit', action='store_true', help='Include historical variants')
args = parser.parse_args()
data = pd.read_csv(args.input)
fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True, constrained_layout=True)
conditions = [('SIR_OBSERVER_PROTECTED', 'Observer protected', '#2563eb'),
              ('SIR_OBSERVER_INFECTABLE', 'Susceptible observer + immediate self-protection', '#dc2626')]
if args.audit:
    conditions += [('LEGACY_INFECTABLE', 'Previous rule: no self-protection, any seed', '#888888'),
                   ('INFECTABLE_COMMON_SEEDS', 'No self-protection, non-observer seed', '#9333ea')]
for ax, network in zip(axes, ['ER', 'RR', 'BA']):
    for condition, label, color in conditions:
        rows = data[(data.networkType == network) & (data.condition == condition)].sort_values('P')
        half = 1.96 * rows.sdRinf / rows.runs.pow(.5)
        ax.plot(rows.P, rows.meanRinf, '--' if condition == 'SIR_OBSERVER_INFECTABLE' else '-',
                lw=1.5, color=color, label=label)
        ax.fill_between(rows.P, (rows.meanRinf-half).clip(lower=0),
                        (rows.meanRinf+half).clip(upper=1), color=color, alpha=.15)
    ax.set(title=network, xlabel=r'Transmission probability $P=\lambda/(\lambda+\mu)$', xlim=(0, 1), ylim=(0, 1))
    ax.grid(ls=':', alpha=.4)
axes[0].set_ylabel(r'Final recovered fraction $R_\infty$')
axes[-1].legend(frameon=False, fontsize=7)
fig.suptitle(f'SIR: N={data.N.iloc[0]:,}, {data.runs.iloc[0]:,} runs/point; '
             + rf'$\phi={data.phi.iloc[0]:g},\ \mu={data.mu.iloc[0]:g}$')
out = Path(args.output)
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=250)
fig.savefig(out.with_suffix('.pdf'))
print(out.resolve())
