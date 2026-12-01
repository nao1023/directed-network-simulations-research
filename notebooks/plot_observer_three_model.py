from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src=Path('copy/observer_three_model/results.csv')
out=Path('copy/observer_three_model/figures/rinf_comparison.png')
d=pd.read_csv(src)
labels={'SIR_OBSERVER_PROTECTED':'SIR observer protected', 'SPIR_OBSERVER_PROTECTED':'SPIR observer protected', 'SPIR_OBSERVER_INFECTABLE':'SPIR observer infectable'}
colors={'SIR_OBSERVER_PROTECTED':'#d62728','SPIR_OBSERVER_PROTECTED':'#1f77b4','SPIR_OBSERVER_INFECTABLE':'#2ca02c'}
fig,axes=plt.subplots(1,3,figsize=(12,3.8),sharey=True,constrained_layout=True)
for ax,net in zip(axes,['ER','RR','BA']):
    for condition in labels:
        g=d[(d.networkType==net)&(d.condition==condition)].sort_values('phi')
        ax.plot(g.phi,g.meanRinf,'o-',ms=3,lw=1.2,color=colors[condition],label=labels[condition])
        sem=1.96*g.sdRinf/(g.runs**.5)
        ax.fill_between(g.phi,g.meanRinf-sem,g.meanRinf+sem,color=colors[condition],alpha=.10)
    ax.set(title=net,xlabel='observer fraction φ',xlim=(0,.3),ylim=(0,1)); ax.grid(ls=':',alpha=.35)
axes[0].set_ylabel('final recovered fraction $R_\\infty$'); axes[-1].legend(frameon=False,fontsize=7)
out.parent.mkdir(parents=True,exist_ok=True); fig.savefig(out,dpi=300); fig.savefig(out.with_suffix('.pdf')); print(out)
