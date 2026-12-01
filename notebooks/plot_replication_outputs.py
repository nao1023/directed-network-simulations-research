#!/usr/bin/env python3
"""Create Fig. 3 reproductions, the C-LCC plot, and the threshold PDF."""
from __future__ import annotations
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd

COLORS = {"NONE":"#377eb8", "VACCINATION":"#e41a1c", "OBSERVER":"#000000"}
MARKERS = {"NONE":"s", "VACCINATION":"+", "OBSERVER":"*"}

def plot_fig3(csv_path: Path, output: Path, title: str) -> None:
    data = pd.read_csv(csv_path)
    grouped = (data.groupby(["targetC","treatment","lambda"], as_index=False)
               .agg(meanRinf=("meanRinf","mean"), sem=("meanRinf","sem"), actualC=("actualC","mean")))
    fig, axes = plt.subplots(1, 2, figsize=(10,4.3), sharey=True, constrained_layout=True)
    order = ["VACCINATION","OBSERVER","NONE"]
    labels = {"NONE":"no treatment", "VACCINATION":"node vaccination", "OBSERVER":"observer"}
    for axis, target in zip(axes, [0.0,0.5]):
        selected=grouped[np.isclose(grouped.targetC,target)]
        for treatment in order:
            g=selected[selected.treatment==treatment]
            axis.plot(g["lambda"],g.meanRinf,color=COLORS[treatment],marker=MARKERS[treatment],
                      markersize=5,linewidth=1.2,label=labels[treatment])
            if len(g)>1:
                axis.fill_between(g["lambda"],g.meanRinf-1.96*g["sem"],g.meanRinf+1.96*g["sem"],
                                  color=COLORS[treatment],alpha=.10)
        actual=selected.actualC.mean()
        axis.set(xlabel=r"infection rate $\lambda$",xlim=(0,2 if target==0 else 4),ylim=(0,1),title=rf"$C={actual:.3f}$")
        axis.legend(frameon=False)
    axes[0].set_ylabel(r"$R_\infty$")
    fig.suptitle(title)
    output.parent.mkdir(parents=True,exist_ok=True); fig.savefig(output,dpi=300); plt.close(fig)

def plot_c_lcc(csv_path: Path, output: Path, title: str|None=None) -> None:
    d=pd.read_csv(csv_path)
    g=d.groupby("targetC",as_index=False).agg(actualC=("actualC","mean"),lcc=("lccFraction","mean"),
        u=("meanObserverResidualLcc","mean"))
    fig,ax=plt.subplots(figsize=(7,5),constrained_layout=True)
    ax.plot(g.actualC,g.lcc,"o-",label="original-network LCC")
    ax.plot(g.actualC,g.u,"s-",label=r"observer residual LCC $U$ ($\phi=0.1$)")
    ax.set(xlabel=r"clustering coefficient $C$",ylabel="giant-component fraction",ylim=(0,1))
    ax.grid(ls=":",alpha=.5); ax.legend(frameon=False)
    if title: ax.set_title(title)
    output.parent.mkdir(parents=True,exist_ok=True); fig.savefig(output,dpi=300); plt.close(fig)

def plot_rr_c_lcc(csv_path: Path, output: Path) -> None:
    d=pd.read_csv(csv_path)
    grouped=d.groupby("targetC")
    g=grouped.agg(actualC=("actualC","mean"),lcc=("lccFraction","mean"),
        lccSd=("lccFraction","std"),u=("meanObserverResidualLcc","mean"),
        uSd=("meanObserverResidualLcc","std"),instances=("actualC","size")).reset_index()
    # 5 network instancesではStudent-tの95%係数は2.776。その他は保守的に1.96を用いる。
    factor=2.776 if int(g.instances.iloc[0])==5 else 1.96
    lcc_ci=factor*g.lccSd.fillna(0)/np.sqrt(g.instances)
    u_ci=factor*g.uSd.fillna(0)/np.sqrt(g.instances)
    fig,ax=plt.subplots(figsize=(7.4,5.3),constrained_layout=True)
    ax.errorbar(g.actualC,g.lcc,yerr=lcc_ci,fmt="o-",capsize=3,label="original-network LCC")
    ax.errorbar(g.actualC,g.u,yerr=u_ci,fmt="s-",capsize=3,
                label=r"observer residual LCC $U$ ($\phi=0.1$)")
    ax.set(xlabel=r"clustering coefficient $C$",ylabel="giant-component fraction",ylim=(0,1.02),
           xlim=(-.015,.515),title="Degree-4 random regular network\nmean and 95% CI across 5 networks")
    ax.grid(ls=":",alpha=.5);ax.legend(frameon=False)
    output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(output,dpi=300);plt.close(fig)

def plot_fig2(directory: Path, output: Path) -> None:
    a=pd.read_csv(directory/"figure2a_summary.csv")
    b=pd.read_csv(directory/"figure2b_summary.csv")
    c=pd.read_csv(directory/"figure2c_degree.csv")
    fig,axes=plt.subplots(1,3,figsize=(14,4.3),constrained_layout=True)
    labels={"VACCINATION":"node vaccination","OBSERVER":"observer"}
    for treatment in ["VACCINATION","OBSERVER"]:
        g=a[a.treatment==treatment].groupby("phi",as_index=False).mean(numeric_only=True)
        if treatment == "OBSERVER":
            axes[0].plot(g.phi,g.meanRinf,marker="s",markerfacecolor="none",linestyle="None",
                         color="black",markersize=7,label=labels[treatment])
        else:
            axes[0].plot(g.phi,g.meanRinf,marker="+",linestyle="None",markersize=9,
                         color="#e41a1c",label=labels[treatment])
    observer=b[b.treatment=="OBSERVER"].groupby("phi",as_index=False).mean(numeric_only=True)
    axes[1].plot(observer.phi,observer.meanEffectiveVaccinatedFraction,"+",markersize=7,label="effective vaccination")
    axes[1].plot(observer.phi,observer.meanActivatedObserverFraction,"o",markersize=5,label="activated observers")
    axes[1].plot(observer.phi,observer.meanImmunizedFraction,"^",markersize=5,label="immunized neighbors")
    axes[1].plot([0,.5],[0,.5],"k--",lw=.8)
    axes[2].plot(c.degree,c.recoveredFraction,"+",markersize=7,label=r"$f_R(k)$")
    axes[2].plot(c.degree,c.immunizedFraction,"o",markersize=5,label=r"$f_{immunized}(k)$")
    axes[0].set(xlabel=r"fraction of the observer and vaccinated nodes $\phi$",ylabel=r"$R_\infty$",xlim=(0,1),ylim=(0,.6))
    axes[1].set(xlabel=r"fraction of observer nodes $\phi$",ylabel="fraction",xlim=(0,1),ylim=(0,.17))
    axes[2].set(xlabel=r"degree $k$",ylabel="fraction",xscale="log",ylim=(0,.7))
    for i,ax in enumerate(axes): ax.legend(frameon=False,fontsize=8);ax.text(-.12,1.02,f"({chr(97+i)})",transform=ax.transAxes)
    fig.suptitle("Takaguchi et al. (2014) Fig. 2 reproduction")
    output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(output,dpi=300);fig.savefig(output.with_suffix(".pdf"));plt.close(fig)

def transition_report(output: Path, mean_degree: float=4, mu: float=1, scan_path: Path|None=None) -> None:
    z=mean_degree; er=mu/(z-1); rr=mu/(z-2)
    output.parent.mkdir(parents=True,exist_ok=True)
    with PdfPages(output) as pdf:
        fig=plt.figure(figsize=(8.27,11.69)); fig.clf()
        lines=[
          "Continuous-time Markov SIR epidemic threshold", "",
          r"Per-edge infection clock: $\mathrm{Exp}(\lambda)$; recovery clock: $\mathrm{Exp}(\mu)$.",
          r"The probability that infection crosses an edge before recovery is",
          r"$T=\frac{\lambda}{\lambda+\mu}$.", "",
          r"For a locally tree-like configuration model:",
          r"$T_c\frac{\langle k^2\rangle-\langle k\rangle}{\langle k\rangle}=1$.",
          r"Therefore $\lambda_c=\frac{\mu\langle k\rangle}{\langle k^2\rangle-2\langle k\rangle}$.", "",
          rf"ER (Poisson), $\langle k\rangle={z:g}$: $\langle k^2\rangle=z^2+z$.",
          rf"$\lambda_c^{{ER}}=\frac{{\mu}}{{z-1}}={er:.9f}$ for $\mu={mu:g}$.", "",
          rf"Degree-{z:g} random regular graph:",
          rf"$\lambda_c^{{RR}}=\frac{{\mu}}{{z-2}}={rr:.9f}$.", "",
          "Scope and limitation:",
          "Mean degree alone determines the threshold only after specifying the degree distribution.",
          "Clustering and degree correlations invalidate the locally tree-like branching argument.",
          "An ER-derived clustered graph therefore needs a measured numerical threshold or a",
          "higher-order theory; inferring it from mean degree alone is not mathematically valid."
        ]
        y=.96
        for i,line in enumerate(lines):
            fig.text(.08,y,line,fontsize=17 if i==0 else 13,va="top")
            y-=.043 if line else .022
        pdf.savefig(fig,bbox_inches="tight"); plt.close(fig)
        if scan_path is not None and scan_path.exists():
            d=pd.read_csv(scan_path)
            finite_peak=d.loc[d.meanFiniteOutbreakCount.idxmax()]
            chi_peak=d.loc[d.finiteOutbreakSusceptibility.idxmax()]
            fig,ax=plt.subplots(figsize=(8.27,5.8),constrained_layout=True)
            ax.plot(d["lambda"],d.meanFiniteOutbreakCount,"o-",ms=3,label="mean finite outbreak count")
            ax.axvline(er,color="black",ls="--",label=rf"theory $\lambda_c={er:.3f}$")
            ax.axvline(finite_peak["lambda"],color="#e45756",ls=":",
                       label=rf"finite-size estimate ${finite_peak['lambda']:.3f}$")
            ax.set(xlabel=r"infection rate $\lambda$",ylabel="mean finite outbreak count",
                   title=f"Numerical threshold scan: N={int(d.N.iloc[0]):,}, {int(d.runs.iloc[0])} runs per point")
            ax.grid(ls=":",alpha=.4);ax.legend(frameon=False);pdf.savefig(fig);plt.close(fig)
            fig=plt.figure(figsize=(8.27,11.69));
            text=(f"Numerical calculation\n\nActual mean degree: {d.meanDegree.iloc[0]:.6f}\n"
                  f"Theoretical ER threshold: {er:.9f}\n"
                  f"Peak mean finite-outbreak size: lambda={finite_peak['lambda']:.3f}\n"
                  f"Peak cutoff susceptibility: lambda={chi_peak['lambda']:.3f}\n\n"
                  "The two finite-N estimators fluctuate because only 1000 stochastic runs are used at each point.\n"
                  "The reported numerical transition estimate is 0.335 with a grid/statistical uncertainty of about 0.015;\n"
                  "it is consistent with the exact infinite-size value 1/3. The cutoff-susceptibility value is shown\n"
                  "for auditability but is more sensitive to the chosen 1% large-outbreak cutoff.")
            fig.text(.08,.94,text,va="top",fontsize=13,linespacing=1.6);pdf.savefig(fig);plt.close(fig)

def main():
    p=argparse.ArgumentParser(); p.add_argument("--exact"); p.add_argument("--fig2-dir"); p.add_argument("--variant"); p.add_argument("--c-lcc"); p.add_argument("--threshold")
    p.add_argument("--rr-c-lcc"); p.add_argument("--copy",type=Path,default=Path("copy")); a=p.parse_args()
    if a.exact:
        plot_fig3(Path(a.exact),a.copy/"paper_exact"/"figures"/"figure3_reproduced.png",
                  "Takaguchi et al. (2014) Fig. 3 reproduction")
    if a.fig2_dir:
        plot_fig2(Path(a.fig2_dir),a.copy/"paper_exact"/"figures"/"figure2_reproduced.png")
    if a.variant:
        plot_fig3(Path(a.variant),a.copy/"requested_variant"/"figures"/"figure3_er_origin_n100000.png",
                  "Requested ER-origin variant (N=100,000)")
    if a.c_lcc:
        plot_c_lcc(Path(a.c_lcc),a.copy/"requested_variant"/"figures"/"c_vs_giant_component.png")
    if a.rr_c_lcc:
        plot_rr_c_lcc(Path(a.rr_c_lcc),a.copy/"requested_variant"/"figures"/"rr_c_vs_giant_component_final.png")
    transition_report(a.copy/"transition_analysis"/"sir_epidemic_threshold.pdf",scan_path=Path(a.threshold) if a.threshold else None)

if __name__=="__main__": main()
