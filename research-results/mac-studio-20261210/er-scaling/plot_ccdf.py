"""Rebuild the two-page CCDF scaling figure from integer histogram counts."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

SIZES = (10000, 20000, 40000, 80000)
CONDITIONS = ((.1, .315), (.3, .46774583))
DATA = Path(__file__).with_name("infection_size_distribution.csv")


def render(target):
    histograms = {(n, f): np.zeros(n + 1, dtype=np.int64) for n in SIZES for f, _ in CONDITIONS}
    with DATA.open(newline="") as file:
        for row in csv.DictReader(file):
            histograms[int(row["N"]), float(row["f"])][int(row["S"])] += int(row["count"])
    with PdfPages(target) as pages:
        for f, t in CONDITIONS:
            fig, axes = plt.subplots(1, 2, figsize=(12, 5.4), layout="constrained")
            for n in SIZES:
                counts = histograms[n, f]
                assert counts.sum() == 1_000_000
                s = np.arange(1, n + 1)
                p = np.cumsum(counts[:0:-1])[::-1] / counts.sum()
                measured = p > 0
                axes[0].scatter(s[measured], p[measured], s=5, label=f"N={n:,}")
                axes[1].scatter((s/n**(2/3))[measured], (np.sqrt(s)*p)[measured], s=5, label=f"N={n:,}")
            axes[0].set(xlabel="Infection size s", ylabel=r"$Pr(Rgeq s)$", title="Complementary cumulative distribution")
            axes[1].set(xlabel=r"$s/N^{2/3}$", ylabel=r"$s^{1/2}Pr(Rgeq s)$", title="Finite-size scaling")
            for ax in axes:
                ax.set(xscale="log", yscale="log")
                ax.grid(alpha=.22)
                ax.legend()
            fig.suptitle(f"ER mean degree 4 · SPIR α=2 · f={f:.1f} · selected T={t:g}\n1,000,000 trials per size")
            pages.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    render(parser.parse_args().output)
