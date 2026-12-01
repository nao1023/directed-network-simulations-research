from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d=pd.read_csv('copy/observer_three_model/lambda_sweep.csv')
labels={'SIR_OBSERVER_PROTECTED':'SIR observer protected','SPIR_OBSERVER_PROTECTED':'SPIR observer protected','SPIR_OBSERVER_INFECTABLE':'SPIR observer infectable'}
colors={'SIR_OBSERVER_PROTECTED':'#d62728','SPIR_OBSERVER_PROTECTED':'#1f77b4','SPIR_OBSERVER_INFECTABLE':'#2ca02c'}
out=Path('copy/observer_three_model/figures/rinf_vs_lambda.png')
fig,axes=plt.subplots(1,3,figsize=(12,3.8),sharey=True,constrained_layout=True)
for ax,net in zip(axes,['ER','RR','BA']):
    for c,label in labels.items():
        g=d[(d.networkType==net)&(d.condition==c)].sort_values('lambda'); sem=1.96*g.sdRinf/(g.runs**.5)
        ax.plot(g['lambda'],g.meanRinf,'o-',ms=3,lw=1.2,color=colors[c],label=label); ax.fill_between(g['lambda'],g.meanRinf-sem,g.meanRinf+sem,color=colors[c],alpha=.1)
    ax.set(title=net,xlabel='infection rate λ',xlim=(0,2),ylim=(0,1)); ax.grid(ls=':',alpha=.35)
axes[0].set_ylabel('final recovered fraction $R_\\infty$'); axes[-1].legend(frameon=False,fontsize=7)
out.parent.mkdir(parents=True,exist_ok=True); fig.savefig(out,dpi=300); fig.savefig(out.with_suffix('.pdf')); print(out)
