"""Plot measured points only. Layout settings can be edited independently of simulation."""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

MODELS = (0, 50, 200)
F_PAIR = (100, 300)
STYLE = {0:("SIR","#288044"),50:(r"SPIR $\alpha=1/2$","#2673ab"),
         200:(r"SPIR $\alpha=2$","#cf7228")}
T_LABEL = r"Transmissibility $T$"
F_LABEL = r"Observer probability $f$"
METRICS = (("r_L",r"$R_L/N$"),("p_L",r"$P_L$"),("r_av",r"$R_{\rm av}/N$"),("delta",r"$\Delta_r$"))
NAMES = {
    3:"図3・ERRGの感染4指標", 4:"図4・累積感染サイズ分布と有限サイズスケーリング",
    5:"図5・ERRGのTとfのカラーマップ", 6:"図6・ERRGとSFNの閾値および大規模感染",
    7:"図7・SFNの次数別感染と隔離効果", 8:"図8・Gleeson型とValdez型の感染比較",
    9:"図9・通常隔離と距離2隔離の比較",
}

def get(rows, **where):
    return [row for row in rows if all(row[k]==v for k,v in where.items())]

def curve(ax,rows,axis,metric,label,color,style="-", marker=None):
    selected=sorted(rows,key=lambda row:row[axis])
    if selected:
        ax.plot([row[axis]/1000 for row in selected],[row[metric] for row in selected],
                linestyle=style, marker=marker, ms=2.5, lw=1.4, color=color, label=label)

def legend(ax, ncol=2):
    handles,labels=ax.get_legend_handles_labels()
    if handles: ax.legend(frameon=False,fontsize=8,ncol=ncol)

def peak(rows):
    selected=sorted(rows,key=lambda row:row["T"])
    if len(selected)<3 or max(r["large_count"] for r in selected)==0:
        return math.nan
    index=max(range(len(selected)),key=lambda i:selected[i]["delta"])
    if index in (0,len(selected)-1): return math.nan
    if not (selected[index]["delta"]>selected[index-1]["delta"]
            and selected[index]["delta"]>selected[index+1]["delta"]): return math.nan
    return selected[index]["T"]/1000

def threshold_rows(rows):
    ans=[]
    for net in sorted({r["network"] for r in rows}):
        for alpha in MODELS:
            for f in sorted({r["f"] for r in rows}):
                tc=peak(get(rows,network=net,alpha=alpha,f=f))
                if net=="ER" and alpha==0 and f/1000>=.268432: tc=math.nan
                ans.append(dict(network=net,alpha=alpha/100,f=f/1000,Tc=tc))
    return ans

def store(root,name,rows):
    with (root/name).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def basic_panels(figure,rows):
    if figure==3:
        metrics=METRICS
        series=[("ER",a,1,"-",STYLE[a][0]) for a in MODELS]
    elif figure==8:
        metrics=(METRICS[0],METRICS[1],METRICS[3])
        series=[(net,a,1,ls,f"{STYLE[a][0]} · {net}")
                for net,ls in (("Gleeson","-"),("Valdez","--")) for a in MODELS]
    else:
        metrics=METRICS[:2]
        series=[("ER",a,r,ls,f"{STYLE[a][0]} · distance {r}")
                for a in (50,200) for r,ls in ((1,"-"),(2,"--"))]
    fig,axes=plt.subplots(2,len(metrics),figsize=(3.4*len(metrics),6),squeeze=False)
    for i,f in enumerate(F_PAIR):
        for j,(metric,label) in enumerate(metrics):
            ax=axes[i,j]
            for net,a,r,ls,name in series:
                curve(ax,get(rows,network=net,f=f,alpha=a,radius=r),"T",metric,name,STYLE[a][1],ls)
            ax.set(xlim=(0,1),xlabel=T_LABEL,ylabel=label,ylim=(0,1) if metric!="delta" else (0,None))
            if figure in (3, 8):
                # Keep the zero-valued measurements clear of the axes.
                ax.set_xlim(-0.025, 1)
                top = ax.get_ylim()[1]
                ax.set_ylim(-0.035 * top, top)
            ax.set_title(fr"({chr(97+i*len(metrics)+j)}) $f={f/1000:g}$",loc="left")
    legend(axes[0,0],2)
    return fig

def fig4(rows,root):
    archive=np.load(root/"Fig4.arrays.npz")
    fig,axes=plt.subplots(2,3,figsize=(11,6.7))
    slopes=[]
    crossing_checks=[]
    windows=((8,64),(16,128),(32,256))
    for i,(f,tc) in enumerate(((100,315),(300,468))):
        subset=get(rows,f=f)
        n=max(r["N"] for r in subset)
        def ccdf(row):
            name="-".join(str(row[k]) for k in ("network","N","f","T","alpha","radius","degree_stats"))
            hist=archive["h-"+name]
            return np.cumsum(hist[::-1])[::-1]/hist.sum()
        ax=axes[i,0]
        for t,style in ((tc-10,"--"),(tc,"-"),(tc+10,"-.")):
            row=get(subset,N=n,T=t)
            if not row: continue
            y=ccdf(row[0]); x=np.arange(1,len(y)); valid=y[1:]>0
            ax.loglog(x[valid],y[1:][valid],style,label=fr"$T={t/1000:.3f}$")
        guide=np.array([8.,256.])
        center=get(subset,N=n,T=tc)[0]
        reference=ccdf(center)[16]*4
        if reference<=0: reference=1
        ax.loglog(guide,reference*guide**-.5,"k:",label=r"$s^{-1/2}$")
        ax.set(xlabel=r"$s$",ylabel=r"$\Pi(s)$")
        legend(ax,2)
        ax=axes[i,1]
        selected=sorted(get(subset,N=n),key=lambda row:row["T"])
        for lo,hi in windows:
            xs,ys=[],[]
            for row in selected:
                y=ccdf(row)
                x=np.arange(lo,min(hi+1,len(y)))
                a=math.nan
                if len(x)==hi-lo+1 and np.all(y[x]*row["trials"]>=5):
                    a=-np.polyfit(np.log(x),np.log(y[x]),1)[0]
                xs.append(row["T"]/1000); ys.append(a)
                slopes.append(dict(f=f/1000,T=row["T"]/1000,lo=lo,hi=hi,a=a))
            ax.plot(xs,ys,".-",ms=3,label=f"{lo}–{hi}")
            crossings=[]
            for jj,(left,right) in enumerate(zip(ys,ys[1:])):
                if not (math.isfinite(left) and math.isfinite(right)): continue
                if left==.5: crossings.append(xs[jj])
                if (left-.5)*(right-.5)<0:
                    crossings.append(xs[jj]+(.5-left)/(right-left)*(xs[jj+1]-xs[jj]))
            if math.isfinite(ys[-1]) and ys[-1]==.5: crossings.append(xs[-1])
            for crossing in crossings or [math.nan]:
                crossing_checks.append(dict(f=f/1000,lo=lo,hi=hi,a_target=0.5,
                                            T_at_crossing=crossing,T_used_for_scaling=tc/1000))
        ax.axhline(.5,color="black",ls=":",lw=1)
        ax.axvline(tc/1000,color=".55",ls=":",lw=1)
        ax.set(xlabel=T_LABEL,ylabel=r"$a$")
        legend(ax,1)
        ax=axes[i,2]
        sizes=get(subset,T=tc)
        for row in sorted(sizes,key=lambda r:r["N"]):
            if row["N"]==100000: continue
            y=ccdf(row); x=np.arange(1,len(y)); valid=y[1:]*row["trials"]>=5
            ax.loglog(x[valid]/row["N"]**(2/3),np.sqrt(x[valid])*y[1:][valid],
                      ".",ms=2,label=f"N={row['N']:,}")
        ax.set(xlabel=r"$s/N^{2/3}$",ylabel=r"$s^{1/2}\Pi(s)$")
        legend(ax,2)
        for j,title in enumerate(("Outbreak size CCDF","Effective exponent","Finite-size scaling")):
            axes[i,j].set_title(fr"({chr(97+i*3+j)}) {title}, $f={f/1000:g}$",loc="left",fontsize=10)
    archive.close()
    store(root,"Fig4_effective_exponents.csv",slopes)
    store(root,"Fig4_half_crossings.csv",crossing_checks)
    return fig

def fig5(rows, root):
    fig,ax=plt.subplots(figsize=(7,5.7))
    fs=sorted({r["f"] for r in rows}); ts=sorted({r["T"] for r in rows})
    data={(r["f"],r["T"]):r["r_L"] for r in rows if r["alpha"]==200}
    color=np.ma.masked_invalid([[data[(f,t)] for t in ts] for f in fs])
    cmap=plt.get_cmap("magma").copy()
    cmap.set_bad("black")
    m=ax.pcolormesh(np.array(ts)/1000,np.array(fs)/1000,color,cmap=cmap,shading="nearest",vmin=0,vmax=1)
    fig.colorbar(m,ax=ax,label=r"SPIR $\alpha=2$: $R_L/N$")
    thresholds=threshold_rows(rows)
    supplement = root / "Fig5_SIR_supplement.csv"
    if supplement.is_file():
        with supplement.open() as stream:
            thresholds.extend(dict(network=r["network"], alpha=float(r["alpha"]),
                                   f=float(r["f"]), Tc=float(r["Tc"])) for r in csv.DictReader(stream))
        thresholds.sort(key=lambda row: (row["network"], row["alpha"], row["f"]))
    store(root,"Fig5_thresholds.csv",thresholds)
    from matplotlib import patheffects

    for a,colour in ((0,"#cfff46"),(50,"#7fe8ff"),(200,"#91cd3e")):
        subset=get(thresholds,alpha=a/100)
        x = [r["Tc"] for r in subset]
        y = [r["f"] for r in subset]
        if a == 0:
            ax.plot(x, y, color="#202020", lw=3)
            ax.plot(x, y, "o-", ms=3.7, lw=1.7, color=colour, markeredgewidth=0, label=STYLE[a][0])
        else:
            ax.plot(x, y, "o-", ms=2.3, lw=1, color=colour, label=STYLE[a][0])

    fc = .268432
    fc_line = ax.axhline(fc, color="white", ls=(0, (5, 3)), lw=2, zorder=4)
    fc_line.set_path_effects([patheffects.withStroke(linewidth=3.5, foreground="#202020")])
    ax.annotate(fr"$f_c = {fc:.3f}$", xy=(.97, fc), xycoords=("axes fraction", "data"),
                xytext=(0, 7), textcoords="offset points", ha="right", va="bottom",
                fontsize=10, color="#202020", zorder=5,
                bbox=dict(boxstyle="round,pad=.24", fc="white", ec="#202020", lw=.7))
    ax.set(xlim=(0,.9),xticks=np.arange(10)/10,ylim=(0,max(fs)/1000),xlabel=T_LABEL,ylabel=F_LABEL)
    handles,labels=ax.get_legend_handles_labels()
    ax.legend(handles,labels,loc="upper left",fontsize=8,facecolor="white",framealpha=.88)
    return fig

def fig6(rows,root):
    fig,axes=plt.subplots(1,3,figsize=(11.5,3.5))
    thresholds=threshold_rows(rows)
    store(root,"Fig6_thresholds.csv",thresholds)
    for net,ls in (("SF","-"),("ER",":")):
        for alpha,(label,color) in STYLE.items():
            sub=get(thresholds,network=net,alpha=alpha/100)
            axes[0].plot([r["f"] for r in sub],[r["Tc"] for r in sub],ls,color=color,label=f"{label} · {net}")
            selected=get(rows,network=net,alpha=alpha,T=500)
            for ax,metric in zip(axes[1:],("p_L","r_L")):
                curve(ax,selected,"f",metric,f"{label} · {net}",color,ls)
    for i,(ax,label) in enumerate(zip(axes,(r"$T_c(f)$",r"$P_L$",r"$R_L/N$"))):
        ax.set(xlim=(-.025,.7),ylim=(-.035,1),xlabel=F_LABEL,ylabel=label)
        ax.set_title(f"({chr(97+i)})"+("  T = 0.5" if i else ""),loc="left")
    legend(axes[0],2)
    return fig

def fig7(root):
    archive=np.load(root/"Fig7.arrays.npz")
    fig,axes=plt.subplots(3,2,figsize=(7.7,7.9))
    records=[]
    for column,f in enumerate(F_PAIR):
        for a,(label,color) in STYLE.items():
            key=next(k for k in archive.files if k.startswith("d-SF-") and k.endswith(f"-{f}-500-{a}-1-1"))
            n=int(key.split("-")[2])
            points=archive[key]
            for k,(infected,direct,onsets,activations,blocked) in enumerate(points):
                if infected:
                    records.append(dict(N=n,f=f/1000,alpha=a/100,k=k,infected=infected,direct=direct,
                        onsets=onsets,activations=activations,blocked_edges=blocked,
                        B_k=direct/infected,F_k=activations/onsets if onsets else math.nan,
                        D_k=blocked/activations if activations else math.nan))
            k=np.arange(len(points))
            infected,direct,onsets,activations,blocked=points.T
            series=((direct,infected),(blocked/n,activations),(activations,onsets))
            for i,(numerator,denominator) in enumerate(series):
                if i==2 and a!=200: continue
                valid=(k>0)&(denominator>0)
                axes[i,column].semilogx(k[valid],numerator[valid]/denominator[valid],
                                         ".-",ms=2,lw=1,color=color,label=label)
        for i,label in enumerate((r"$B(k)$",r"$D(k)/N$",r"$F(k)$")):
            axes[i,column].set(xlabel=r"Degree $k$",ylabel=label)
            top = 1.03 if i == 2 else axes[i,column].get_ylim()[1]
            axes[i,column].set_ylim(-.035 * top, top)
            axes[i,column].set_title(fr"({chr(97+2*i+column)}) $f={f/1000:g}$",loc="left")
    legend(axes[0,0],2)
    archive.close()
    store(root,"Fig7_degree_counts.csv",records)
    return fig

def render(figure,rows,root,mode):
    if figure in (3,8,9):
        fig=basic_panels(figure,rows)
    else:
        builder={4:lambda:fig4(rows,root),5:lambda:fig5(rows,root),6:lambda:fig6(rows,root),7:lambda:fig7(root)}
        fig=builder[figure]()
    trial_text="SMOKE TEST · 80 trials per point" if mode=="smoke" else "100,000 trials per point"
    if figure == 4 and mode == "full": trial_text = "Scaling: 1,000,000 trials per point · CCDF and slope panels: 100,000"
    sizes=sorted({r["N"] for r in rows})
    size_text=f"N={sizes[0]:,}" if len(sizes)==1 else "N varies by panel"
    if figure == 5:
        fig.tight_layout()
    else:
        fig.suptitle(f"Fig. {figure}  |  {size_text}  |  {trial_text}",fontsize=11)
        fig.tight_layout(rect=(0,0,1,.94))
    folder=root/"figures"
    file=folder/(NAMES[figure]+".pdf")
    temporary=folder/(".temporary-"+file.name)
    fig.savefig(temporary,format="pdf",bbox_inches="tight")
    temporary.replace(file)
    plt.close(fig)
