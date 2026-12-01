"""Audit observer-mediated infection chains and show onset versus local escape and ablation."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

parser=argparse.ArgumentParser()
parser.add_argument('--output-dir',type=Path,default=Path('out/observer_escape_diagnostics_n10000'))
args=parser.parse_args();out=args.output_dir
original=pd.read_csv('out/reactive_observer_sir_spir_n10000/results.csv')
s=pd.read_csv(out/'summary.csv')
plan=pd.read_csv(out/'plan.csv')
assert len(s)==9*len(plan)
assert s.runs.eq(1000).all() and s.N.eq(10000).all()
assert not s.isna().any().any()
keys=['networkType','phi','P','model','mu1','mu2']
normal=s[s.condition.eq('NORMAL')].copy()
comparison=normal.merge(original,on=keys,suffixes=('_traced','_original'),validate='one_to_one')
for metric in ['meanRinf','sdRinf','majorOutbreakProbability']:
    assert np.allclose(comparison[metric+'_traced'],comparison[metric+'_original'],atol=1e-12,rtol=0)
blocked=s[s.condition.eq('BLOCK_OBSERVER_OUTGOING')]
assert blocked.sum_observerTransmissionEvents.eq(0).all()
assert blocked.sum_observerDescendantCases.eq(0).all()
assert (s.sum_infectedObservers==s.sum_observerInfectionsFromP).all()
assert (s.sum_forwardingObservers==s.sum_locallyContainedForwardingObservers+s.sum_escapingObservers).all()
assert (s.sum_escapingBeforeDetection<=s.sum_escapingObservers).all()
assert (s.sum_directThreeHopBeforeDetection<=s.sum_escapingBeforeDetection).all()
for col in ['infectedObservers','forwardingObservers','escapingObservers','escapingBeforeDetection','escapingBeforeInfectorOnset','directThreeHopBeforeDetection']:
    s['prob_'+col]=s['runsWith_'+col]/s.runs
s['fraction_infectedObservers_forwarding']=s.sum_forwardingObservers/s.sum_infectedObservers.replace(0,np.nan)
s['fraction_infectedObservers_escape']=s.sum_escapingObservers/s.sum_infectedObservers.replace(0,np.nan)
s['fraction_infectedObservers_escapeBeforeDetection']=s.sum_escapingBeforeDetection/s.sum_infectedObservers.replace(0,np.nan)
s['fraction_forwardingObservers_locallyContained']=s.sum_locallyContainedForwardingObservers/s.sum_forwardingObservers.replace(0,np.nan)
s['fraction_infections_withObserverAncestor']=s.sum_observerDescendantCases/(s.runs*s.N*s.meanRinf)
s.to_csv(out/'mechanism_rates.csv',index=False)

# Read only the minimal raw columns needed for pairing and conditional outcome checks.
cols=keys+['condition','run','recoveredCount','escapingBeforeDetection','escapingObservers','infectedObservers']
raw=pd.read_csv(out/'raw_runs.csv.gz',usecols=cols)
assert len(raw)==int(s.runs.sum())
assert not raw.duplicated(keys+['condition','run']).any()
rows=[]
for k,g in raw.groupby(keys):
    a=g[g.condition.eq('NORMAL')].set_index('run').sort_index()
    b=g[g.condition.eq('BLOCK_OBSERVER_OUTGOING')].set_index('run').sort_index()
    if b.empty:continue
    assert len(a)==len(b)==1000
    delta=(a.recoveredCount-b.recoveredCount)/10000
    risk_delta=a.recoveredCount.ge(100).astype(int)-b.recoveredCount.ge(100).astype(int)
    event=a.escapingBeforeDetection.gt(0)
    row=dict(zip(keys,k))
    row.update(deltaMeanRinf=delta.mean(),paired95HalfWidth=1.96*delta.std(ddof=1)/np.sqrt(len(delta)),
               deltaMajorProbability=risk_delta.mean(),escapeRuns=int(event.sum()),
               majorRunsWithEscape=int((event&a.recoveredCount.ge(100)).sum()),
               majorProbabilityGivenEscape=float(a.loc[event,'recoveredCount'].ge(100).mean()) if event.any() else np.nan,
               majorProbabilityWithoutEscape=float(a.loc[~event,'recoveredCount'].ge(100).mean()) if (~event).any() else np.nan)
    rows.append(row)
ablation=pd.DataFrame(rows);ablation.to_csv(out/'paired_ablation.csv',index=False)
summary={'points':len(plan),'conditions':len(s),'epidemic_runs':int(s.runs.sum()),
         'original_trajectory_summary_matches':True,'observer_infection_source_is_P':True,
         'blocked_observer_outgoing_events':0,'checks_passed':True,
         'note':'Finite-size crossings and observed genealogies do not determine an infinite-size critical point.'}
(out/'verification.json').write_text(json.dumps(summary,indent=2)+'\n')

colors={.25:'#7c3aed',.5:'#dc2626',1.:'#16a34a',1.5:'#0284c7'}
phis=[.05,.1,.3];nets=['ER','RR','BA']
figures=out/'figures';figures.mkdir(exist_ok=True)
with PdfPages(figures/'observer_escape_analysis.pdf') as pdf:
    fig,axes=plt.subplots(3,3,figsize=(13,10),sharey=True,constrained_layout=True)
    onset=pd.read_csv(out/'existing_onset_values.csv')
    for i,phi in enumerate(phis):
        for j,net in enumerate(nets):
            ax=axes[i,j];g=original[original.networkType.eq(net)&original.phi.eq(phi)]
            for mu in [.25,.5,1.,1.5]:
                q=g[g.model.eq('SPIR')&g.mu1.eq(mu)].sort_values('P')
                ax.plot(q.P,q.meanRinf,color=colors[mu],label=rf'SPIR $\mu_1={mu:g}$',lw=1.4)
            q=g[g.model.eq('SIR')].sort_values('P');ax.plot(q.P,q.meanRinf,'k--',lw=1.5,label='SIR')
            levels=onset[onset.networkType.eq(net)&onset.phi.eq(phi)]['P_meanR_0.01']
            ax.set(xlim=(levels.min()-.06,levels.max()+.06),ylim=(0,.06),title=rf'{net}, $\phi={phi:g}$')
            ax.axhline(.01,color='#aaa',ls=':',lw=1);ax.grid(ls=':',alpha=.3)
            if i==2:ax.set_xlabel('P')
            if j==0:ax.set_ylabel(r'Mean $R_\infty$ (zoomed)')
    axes[0,0].legend(frameon=False,fontsize=7)
    fig.suptitle('Onsets are close but are not identical; horizontal guide = 1% final size')
    fig.savefig(figures/'onset_zoom.png',dpi=220);pdf.savefig(fig);plt.close(fig)

    for measure,name,title in [
        ('prob_escapingBeforeDetection','escape_probability','Fraction of epidemic runs with observer-lineage escape before observer detection'),
        ('fraction_infectedObservers_escapeBeforeDetection','escape_given_observer_infection','Fraction of infected observers whose lineage escapes before detection')]:
        fig,axes=plt.subplots(3,3,figsize=(13,10),sharex=True,sharey=True,constrained_layout=True)
        for i,phi in enumerate(phis):
            for j,net in enumerate(nets):
                ax=axes[i,j]
                for mu in [.25,.5,1.,1.5]:
                    q=s[s.condition.eq('NORMAL')&s.model.eq('SPIR')&s.phi.eq(phi)&s.networkType.eq(net)&s.mu1.eq(mu)].sort_values('P')
                    ax.plot(q.P,q[measure],'o-',ms=2.5,color=colors[mu],label=rf'$\mu_1={mu:g}$',lw=1.1)
                ax.set(xlim=(.1,.9),ylim=(0,1),title=rf'{net}, $\phi={phi:g}$');ax.grid(ls=':',alpha=.3)
                if i==2:ax.set_xlabel('P')
                if j==0:ax.set_ylabel('Fraction')
        axes[0,0].legend(frameon=False,fontsize=8)
        fig.suptitle(title,fontsize=12);fig.savefig(figures/f'{name}.png',dpi=220);pdf.savefig(fig);plt.close(fig)

    fig,axes=plt.subplots(3,3,figsize=(13,10),sharex=True,sharey=True,constrained_layout=True)
    for i,phi in enumerate(phis):
        for j,net in enumerate(nets):
            ax=axes[i,j]
            for mu in [.25,.5,1.,1.5]:
                q=ablation[ablation.phi.eq(phi)&ablation.networkType.eq(net)&ablation.mu1.eq(mu)].sort_values('P')
                ax.plot(q.P,q.deltaMeanRinf,'o-',ms=2.5,color=colors[mu],label=rf'$\mu_1={mu:g}$',lw=1.1)
                ax.fill_between(q.P,q.deltaMeanRinf-q.paired95HalfWidth,q.deltaMeanRinf+q.paired95HalfWidth,color=colors[mu],alpha=.1)
            ax.axhline(0,color='gray',ls=':');ax.grid(ls=':',alpha=.3)
            ax.set(xlim=(.1,.9),title=rf'{net}, $\phi={phi:g}$')
            if i==2:ax.set_xlabel('P')
            if j==0:ax.set_ylabel(r'$R_\infty$ normal minus blocked observer forwarding')
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.suptitle('Counterfactual: effect of allowing infected observers to transmit',fontsize=12)
    fig.savefig(figures/'forwarding_ablation.png',dpi=220);pdf.savefig(fig);plt.close(fig)
print(json.dumps(summary,indent=2))
for net,phi,p in [('ER',.1,.3),('RR',.1,.38),('BA',.1,.24),('RR',.3,.5),('RR',.05,.36)]:
    q=s[s.condition.eq('NORMAL')&s.model.eq('SPIR')&s.networkType.eq(net)&s.phi.eq(phi)&s.P.eq(p)]
    print('\n',net,phi,p)
    print(q[['mu1','meanRinf','prob_infectedObservers','prob_forwardingObservers','prob_escapingBeforeDetection','fraction_infectedObservers_escapeBeforeDetection','fraction_forwardingObservers_locallyContained']].to_string(index=False))
