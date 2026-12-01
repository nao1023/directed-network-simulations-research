from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

d=pd.read_csv('copy/psir_pspir_observer_infectable_n100000/results_pstep010.csv')
out=Path('copy/psir_pspir_observer_infectable_n100000/figures')
out.mkdir(parents=True,exist_ok=True)
phis=sorted(d.phi.unique()); mu1s=sorted(d.mu1.unique()); nets=['ER','RR','BA']
with PdfPages(out/'rinf_vs_P_mu1_all.pdf') as pdf:
  for mu1 in mu1s:
    fig,axes=plt.subplots(len(phis),3,figsize=(12,3.0*len(phis)),sharex=True,sharey=True,squeeze=False,constrained_layout=True)
    for row,phi in enumerate(phis):
      for col,net in enumerate(nets):
        ax=axes[row][col]
        s=d[(d.networkType==net)&(d.phi==phi)&(d.model=='SIR')].sort_values('P')
        ax.plot(s.P,s.meanRinf,'o-',ms=3,lw=1.1,color='#d62728',label='SIR observer infectable')
        q=d[(d.networkType==net)&(d.phi==phi)&(d.model=='SPIR')&(abs(d.mu1-mu1)<1e-9)].sort_values('P')
        ax.plot(q.P,q.meanRinf,'o-',ms=3,lw=1.1,color='#1f77b4',label=f'SPIR μ1={mu1:g}, μ2={2-mu1:g}')
        ax.fill_between(q.P,q.ci95Lower,q.ci95Upper,color='#1f77b4',alpha=.10)
        ax.set(xlim=(0,.9),ylim=(0,1),title=f'{net}, φ={phi:g}',xlabel='P',ylabel='$R_\\infty$'); ax.grid(ls=':',alpha=.3)
        if row==0 and col==0: ax.legend(frameon=False,fontsize=8)
    fig.suptitle(f'Observer-infectable comparison, N=100,000, 1,000 runs; μ1={mu1:g}, μ2={2-mu1:g}',fontsize=13)
    pdf.savefig(fig); fig.savefig(out/f'rinf_vs_P_mu1_{mu1:g}.png',dpi=250); plt.close(fig)
print(out/'rinf_vs_P_mu1_all.pdf')
