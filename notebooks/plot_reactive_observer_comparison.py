"""Plot measured, matched-P SIR/SPIR results with reactive observer quarantine."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', type=Path, default=Path('out/reactive_observer_sir_spir_n10000/results.csv'))
parser.add_argument('--output-dir', type=Path)
args = parser.parse_args()
data = pd.read_csv(args.input)
out = args.output_dir or args.input.parent / 'figures'
out.mkdir(parents=True, exist_ok=True)
networks = ['ER', 'RR', 'BA']
phis = sorted(data.phi.unique())
onsets = sorted(data.loc[data.model.eq('SPIR'), 'mu1'].unique())
colors = {.25: '#7c3aed', .5: '#dc2626', 1.: '#16a34a', 1.5: '#0284c7'}
n, runs = int(data.N.iloc[0]), int(data.runs.iloc[0])


def plot_size(selected):
    fig, axes = plt.subplots(len(phis), 3, figsize=(13, 3.4*len(phis)),
                             sharex=True, sharey=True, squeeze=False, constrained_layout=True)
    for row, phi in enumerate(phis):
        for col, network in enumerate(networks):
            ax = axes[row, col]
            group = data[data.networkType.eq(network) & data.phi.sub(phi).abs().lt(1e-9)]
            for onset in selected:
                sp = group[group.model.eq('SPIR') & group.mu1.sub(onset).abs().lt(1e-9)].sort_values('P')
                recovery = float(sp.mu2.iloc[0])
                color = colors[onset]
                ax.plot(sp.P, sp.meanRinf, color=color, lw=1.4,
                        label=rf'SPIR: $\mu_1={onset:g},\ \mu_2={recovery:g}$')
                ax.fill_between(sp.P, sp.ci95Lower, sp.ci95Upper, color=color, alpha=.08)
            sir = group[group.model.eq('SIR')].sort_values('P')
            ax.plot(sir.P, sir.meanRinf, color='#111827', lw=1.8, ls='--', label=r'SIR: $\mu=1$', zorder=4)
            ax.fill_between(sir.P, sir.ci95Lower, sir.ci95Upper, color='#111827', alpha=.08)
            ax.set(title=rf'{network} | $\phi={phi:g}$', xlim=(0, data.P.max()), ylim=(0, 1))
            ax.grid(ls=':', alpha=.35)
            if row == len(phis)-1:
                ax.set_xlabel('Edge transmission probability $P$')
            if col == 0:
                ax.set_ylabel(r'Mean final infected fraction $R_\infty$')
    axes[0, 0].legend(frameon=False, fontsize=7, loc='upper left')
    fig.suptitle(f'SIR / SPIR: N={n:,}, {runs:,} runs per point\n'
                 'Reactive observers: self-protection and quarantine of P/I neighbors', fontsize=13)
    return fig


with PdfPages(out/'sir_spir_comparison.pdf') as pdf:
    fig = plot_size(onsets)
    fig.savefig(out/'sir_spir_all_mu1.png', dpi=220)
    pdf.savefig(fig)
    plt.close(fig)
    for onset in onsets:
        fig = plot_size([onset])
        fig.savefig(out/f'sir_spir_mu1_{onset:g}.png', dpi=220)
        pdf.savefig(fig)
        plt.close(fig)

fig, axes = plt.subplots(len(phis), 3, figsize=(13, 3.2*len(phis)),
                         sharex=True, sharey=True, squeeze=False, constrained_layout=True)
for row, phi in enumerate(phis):
    for col, network in enumerate(networks):
        ax = axes[row, col]
        group = data[data.networkType.eq(network) & data.phi.sub(phi).abs().lt(1e-9)]
        for onset in onsets:
            sp = group[group.model.eq('SPIR') & group.mu1.sub(onset).abs().lt(1e-9)].sort_values('P')
            ax.plot(sp.P, sp.meanRecoveredObserverFraction / phi, color=colors[onset],
                    label=rf'$\mu_1={onset:g}$', lw=1.4)
        ax.axhline(0, ls='--', color='black', label='SIR', lw=1)
        ax.set(title=rf'{network} | $\phi={phi:g}$', xlim=(0, data.P.max()), ylim=(0, 1))
        ax.grid(ls=':', alpha=.35)
        if row == len(phis)-1:
            ax.set_xlabel('Edge transmission probability $P$')
        if col == 0:
            ax.set_ylabel('Fraction of observers ever infected')
axes[0, 0].legend(frameon=False, fontsize=8)
fig.suptitle('Observers can be infected during the invisible P stage in SPIR', fontsize=13)
fig.savefig(out/'observer_infection_fraction.png', dpi=220)
plt.close(fig)
print(out.resolve())
