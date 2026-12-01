from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
out=Path('out/observer_escape_diagnostics_n10000')
x=pd.read_csv('out/reactive_observer_sir_spir_n10000/results.csv')
s=pd.read_csv(out/'mechanism_rates.csv')
x=x[x.networkType.eq('RR')&x.phi.eq(.3)]
s=s[s.networkType.eq('RR')&s.phi.eq(.3)]
colors={.25:'#7c3aed',.5:'#dc2626',1.:'#16a34a',1.5:'#0284c7'}
fig,axes=plt.subplots(1,3,figsize=(13,4),constrained_layout=True)
for mu,c in colors.items():
 q=x[x.model.eq('SPIR')&x.mu1.eq(mu)].sort_values('P')
 axes[0].plot(q.P,q.meanRinf,color=c,label=rf'SPIR $\mu_1={mu:g}$')
 q=s[s.model.eq('SPIR')&s.mu1.eq(mu)&s.condition.eq('NORMAL')].sort_values('P')
 axes[1].plot(q.P,100*q.prob_escapingBeforeDetection,'o-',ms=3,color=c,label=rf'$\mu_1={mu:g}$')
q=x[x.model.eq('SIR')].sort_values('P')
axes[0].plot(q.P,q.meanRinf,'k--',label='SIR')
axes[0].axhline(.01,color='gray',ls=':',lw=1)
axes[0].set(title='Onset zoom',xlim=(.4,.55),ylim=(0,.06),ylabel=r'Mean $R_\infty$',xlabel='P')
axes[0].legend(frameon=False,fontsize=8)
axes[1].set(title='Escape before observer detection',xlim=(.4,.55),ylim=(0,80),ylabel='Epidemic runs with escape (%)',xlabel='P')
q=s[s.mu1.eq(.25)&s.model.eq('SPIR')]
for condition,label,c in [('NORMAL','SPIR, normal','#7c3aed'),('BLOCK_OBSERVER_OUTGOING','SPIR, observer forwarding blocked','#f97316')]:
 g=q[q.condition.eq(condition)].sort_values('P')
 axes[2].plot(g.P,g.meanRinf,'o-',ms=3,color=c,label=label)
g=x[x.model.eq('SIR')].sort_values('P');axes[2].plot(g.P,g.meanRinf,'k--',label='SIR')
axes[2].set(title=r'Forwarding control: $\mu_1=0.25$',xlim=(.4,.55),ylim=(0,.06),ylabel=r'Mean $R_\infty$',xlabel='P')
axes[2].legend(frameon=False,fontsize=7)
for ax in axes:
 ax.axvline(.5,color='gray',ls=':',lw=.8)
 ax.grid(ls=':',alpha=.3)
fig.suptitle(r'RR, $\phi=0.30$: N=10,000, 1,000 runs per point',fontsize=14)
fig.savefig(out/'figures/focused_escape_and_onset.png',dpi=240)
fig.savefig(out/'figures/focused_escape_and_onset.pdf')
