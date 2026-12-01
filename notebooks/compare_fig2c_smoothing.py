#!/usr/bin/env python3
"""Compare degree-wise and binned estimators for Takaguchi Fig. 2(c)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

src=Path("copy/figure2_continuous_c/data/figure2c_degree.csv")
out=Path("copy/figure2_continuous_c/figures/fig2c_smoothing_comparison.png")
d=pd.read_csv(src)

def weighted_bin(data, edges):
    q=data.copy(); q["bin"]=pd.cut(q.degree,edges,include_lowest=True)
    rows=[]
    for _,g in q.groupby("bin",observed=True):
        w=g.nodeCount.to_numpy(float); total=w.sum()
        if total==0: continue
        rows.append((np.average(g.degree,weights=w),
                     np.average(g.recoveredFraction,weights=w),
                     np.average(g.immunizedFraction,weights=w),int(total)))
    return pd.DataFrame(rows,columns=["degree","recoveredFraction","immunizedFraction","nodeCount"])

log_edges=np.unique(np.r_[2, np.ceil(np.geomspace(3,220,18)).astype(int)])
logb=weighted_bin(d,log_edges)
rows=[]; acc=[]; count=0
for _,r in d.sort_values("degree").iterrows():
    acc.append(r); count+=int(r.nodeCount)
    if count>=250:
        g=pd.DataFrame(acc); w=g.nodeCount.to_numpy(float)
        rows.append((np.average(g.degree,weights=w),np.average(g.recoveredFraction,weights=w),
                     np.average(g.immunizedFraction,weights=w),int(w.sum())))
        acc=[]; count=0
if acc:
    g=pd.DataFrame(acc); w=g.nodeCount.to_numpy(float)
    rows.append((np.average(g.degree,weights=w),np.average(g.recoveredFraction,weights=w),
                 np.average(g.immunizedFraction,weights=w),int(w.sum())))
adaptive=pd.DataFrame(rows,columns=logb.columns)

fig,ax=plt.subplots(1,4,figsize=(16,4),sharey=True,constrained_layout=True)
for a,title,dd in [(ax[0],"raw degree-wise",d),(ax[1],"logarithmic bins",logb),(ax[2],"adaptive bins (≥250 nodes)",adaptive)]:
    a.plot(dd.degree,dd.recoveredFraction,"+",color="#e41a1c",ms=7,label=r"$f_R(k)$")
    a.plot(dd.degree,dd.immunizedFraction,"o",mfc="none",color="black",ms=6,label=r"$f_{immunized}(k)$")
    a.set_title(title); a.set_xscale("log"); a.set_xlim(1.8,220); a.set_ylim(0,.7); a.grid(ls=":",alpha=.3); a.set_xlabel("degree k")
ax[3].plot(d.degree,d.recoveredFraction,"+",color="#e41a1c",alpha=.18,ms=5)
ax[3].plot(d.degree,d.immunizedFraction,"o",mfc="none",color="black",alpha=.18,ms=4)
ax[3].plot(logb.degree,logb.recoveredFraction,"-",color="#e41a1c",lw=1.5,label=r"$f_R(k)$ log-bin mean")
ax[3].plot(logb.degree,logb.immunizedFraction,"-",color="black",lw=1.5,label=r"$f_{immunized}(k)$ log-bin mean")
ax[3].set_title("raw + log-bin curve"); ax[3].set_xscale("log"); ax[3].set_xlim(1.8,220); ax[3].set_ylim(0,.7); ax[3].set_xlabel("degree k"); ax[3].grid(ls=":",alpha=.3)
ax[0].set_ylabel("fraction"); ax[0].legend(frameon=False,fontsize=8)
fig.suptitle("Fig. 2(c): estimator comparison")
out.parent.mkdir(parents=True,exist_ok=True); fig.savefig(out,dpi=300); fig.savefig(out.with_suffix(".pdf")); plt.close(fig)
print(out)
