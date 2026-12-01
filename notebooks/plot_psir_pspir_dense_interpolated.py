from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

d=pd.read_csv('copy/psir_pspir_observer_infectable_n100000/results_pstep010.csv')
out=Path('copy/psir_pspir_observer_infectable_n100000/figures_pstep001_interpolated'); out.mkdir(parents=True,exist_ok=True)
phis=sorted(d.phi.unique()); mu1s=sorted(d.mu1.unique()); nets=['ER','RR','BA']
with PdfPages(out/'rinf_vs_P_mu1_all.pdf') as pdf:
  for mu1 in mu1s:
    fig,axes=plt.subplots(len(phis),3,figsize=(12,3*len(phis)),sharex=True,sharey=True,squeeze=False,constrained_layout=True)
    for row,phi in enumerate(phis):
      for col,net in enumerate(nets):
        ax=axes[row][col]; dense=np.arange(0,.9001,.01)
        for model,color,label in [('SIR','#d62728','SIR observer infectable'),('SPIR','#1f77b4',f'SPIR observer infectable, μ1={mu1:g}, μ2={2-mu1:g}')]:
          if model=='SIR': q=d[(d.networkType==net)&(d.phi==phi)&(d.model==model)].sort_values('P')
          else: q=d[(d.networkType==net)&(d.phi==phi)&(d.model==model)&(abs(d.mu1-mu1)<1e-9)].sort_values('P')
          ax.plot(dense,np.interp(dense,q.P,q.meanRinf),color=color,lw=1.4,label=label)
          ax.plot(q.P,q.meanRinf,'o',ms=2.5,color=color,alpha=.55)
        ax.set(title=f'{net}, φ={phi:g}',xlabel='P (0.01 interpolated)',ylabel='$R_\\infty$',xlim=(0,.9),ylim=(0,1)); ax.grid(ls=':',alpha=.3)
        if row==0 and col==0: ax.legend(frameon=False,fontsize=7)
    fig.suptitle(f'Interpolated dense plot; N=100,000, 1,000-run points; μ1={mu1:g}, μ2={2-mu1:g}',fontsize=13)
    pdf.savefig(fig); fig.savefig(out/f'rinf_vs_P_mu1_{mu1:g}.png',dpi=250); plt.close(fig)
print(out/'rinf_vs_P_mu1_all.pdf')
