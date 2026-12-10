"""Verify saved trial streams and produce the five degree-10 PDFs."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

MODELS = ("ERRG", "Gleeson_K6", "Valdez_K6", "Gleeson_K10")

MODEL_NAMES = ("SIR", "SPIR α=1/2", "SPIR α=2")
NETWORK_NAMES = ("ERRG", "Gleeson K6", "Valdez K6", "Gleeson K10")
MODEL_COLORS = ("#267146", "#265da1", "#b7501f")
NETWORK_COLORS = ("#30343b", "#186b9b", "#9a3773", "#b55e1c")
METRICS = (r"$r_L$", r"$p_L$", r"$r_{av}$", r"$\Delta_r$")
FILES = ("平均次数10_ERRG_Fig2.pdf", "平均次数10_Gleeson_K6_Fig2.pdf",
         "平均次数10_Valdez_K6_Fig2.pdf", "平均次数10_Gleeson_K10_Fig2.pdf", "平均次数10_4ネットワーク比較.pdf")


def aggregate(root, n):
    curves = np.full((4,2,3,100,4), np.nan)
    seen = set()
    with (root/"summary.csv").open() as stream:
        for row in csv.DictReader(stream):
            assert int(row["N"]) == n and int(row["trials"]) == 100000
            i = (MODELS.index(row["network"]), (.1,.3).index(float(row["f"])),
                 MODEL_NAMES.index(row["model"]), round(float(row["T"])*100))
            assert i not in seen
            seen.add(i)
            curves[i] = [float(row[k]) for k in ("r_L", "p_L", "r_av", "Delta_r")]
    assert len(seen) == 2400
    with (root/"giant_uc_mean.csv").open() as stream:
        uc = {(MODELS.index(r["network"]), int(r["rep"]), (.1,.3).index(float(r["f"]))):
              float(r["mean_giant_UC"]) for r in csv.DictReader(stream)}
    assert len(uc) == 80
    return curves, uc


def plot_page(curves, n, network=None, model=None, fraction=None):
    fig, axes = plt.subplots(2 if network is not None else 1, 4, figsize=(15, 8 if network is not None else 4.6),
                             layout="constrained", squeeze=False)
    fig.suptitle((f"{NETWORK_NAMES[network]} | Fig. 2" if network is not None else
                  f"Four networks | {MODEL_NAMES[model]} | f={(.1,.3)[fraction]:.1f}") +
                 f" | N={n:,} | 100,000 trials per point | Large: R > √N")
    grid = np.arange(100)/100
    for row, panels in enumerate(axes):
        f = row if network is not None else fraction
        for col, ax in enumerate(panels):
            if network is not None:
                for m, (label,color) in enumerate(zip(MODEL_NAMES,MODEL_COLORS)):
                    ax.plot(grid,curves[network,f,m,:,col],color=color,ls="--" if m==0 else "-",label=label)
            else:
                for j, (label,color) in enumerate(zip(NETWORK_NAMES,NETWORK_COLORS)):
                    ax.plot(grid,curves[j,f,model,:,col],color=color,label=label)
            ax.set(xlabel="T",ylabel=METRICS[col],title=f"({chr(97+row*4+col)})  f={(.1,.3)[f]:.1f}",xlim=(0,1))
            ax.grid(alpha=.2)
    axes[0,0].legend(fontsize=8)
    return fig


def topology_page(root, n, uc):
    fig, ax = plt.subplots(figsize=(14, 5), layout="constrained")
    ax.axis("off")
    ax.set_title(f"Network audit | N={n:,} | 10 realizations per network", fontsize=19, loc="left")
    columns = ["Network","Mean degree","Degree range","Degree SD","Mean clustering","Giant / N","Giant UC f=.1","Giant UC f=.3"]
    data = []
    for index, model in enumerate(MODELS):
        records = [json.loads((root/"graphs"/f"{model}-{r:02d}.json").read_text()) for r in range(10)]
        degree_arrays = [np.nonzero(record["degrees"])[0] for record in records]
        sds = [np.sqrt(np.average((np.arange(len(r["degrees"]))-10)**2,weights=r["degrees"])) for r in records]
        fmt = lambda vals: f"{min(vals):.3f} – {max(vals):.3f}"
        data.append((NETWORK_NAMES[index],"10",f"{min(d.min() for d in degree_arrays)}–{max(d.max() for d in degree_arrays)}",
                     fmt(sds),fmt([r["mean_clustering"] for r in records]),fmt([r["giant"]/n for r in records]),
                     *[f"{np.mean([uc[index,r,f] for r in range(10)])/n:.4f}" for f in range(2)]))
    table = ax.table(cellText=data,colLabels=columns,cellLoc="center",loc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    table.scale(1,2.2)
    ax.text(.015,.12,"Giant UC: fraction of all vertices in the largest unobserved component, averaged over the exact trial masks.", transform=ax.transAxes)
    ax.text(.015,.07,"Graph degree and clustering ranges are across the ten sampled graphs; detailed degree histograms are in graphs/*.json.", transform=ax.transAxes)
    return fig


def render(root, n, out):
    data, uc = aggregate(root,n)
    for i, name in enumerate(FILES):
        target = out / name
        staging = target.with_suffix(".partial.pdf")
        with PdfPages(staging) as pdf:
            if i<4:
                fig = plot_page(data,n,network=i)
                pdf.savefig(fig)
                plt.close(fig)
            else:
                fig = topology_page(root,n,uc)
                pdf.savefig(fig)
                plt.close(fig)
                for f in range(2):
                    for m in range(3):
                        fig = plot_page(data,n,model=m,fraction=f)
                        pdf.savefig(fig)
                        plt.close(fig)
        staging.replace(target)
        print(target,flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    render(Path(__file__).resolve().parent, 100020, args.output)
