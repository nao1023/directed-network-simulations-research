#!/usr/bin/env python3
"""summary_results.csvからER・BA・clustered observer実験を比較図示する。"""

from __future__ import annotations
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", nargs="?", type=Path,
                        default=Path("out/observer-model/summary_results.csv"))
    parser.add_argument("-o", "--output", type=Path,
                        default=Path("out/observer-model/comparison.png"))
    args = parser.parse_args()
    data = pd.read_csv(args.input)
    required = {"networkType", "phi", "meanFinalEpidemicFraction",
                "ci95LowerFinalEpidemicFraction", "ci95UpperFinalEpidemicFraction",
                "meanPeakInfectedFraction", "meanImmunizedFraction", "meanDuration"}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"missing columns: {sorted(missing)}")

    plt.rcParams.update({"font.family": "serif", "font.size": 11,
                         "axes.grid": True, "grid.linestyle": ":", "grid.linewidth": 0.5})
    colors = {"ER": "#4C78A8", "BA": "#E45756", "CLUSTERED": "#59A14F"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    panels = [
        ("meanFinalEpidemicFraction", r"Final epidemic size $R_\infty$"),
        ("meanPeakInfectedFraction", "Peak infected fraction"),
        ("meanImmunizedFraction", "Immunized fraction"),
        ("meanDuration", "Epidemic duration"),
    ]
    for network_type, group in data.groupby("networkType", sort=False):
        group = group.sort_values("phi")
        color = colors.get(network_type)
        for axis, (column, label) in zip(axes.flat, panels):
            axis.plot(group["phi"], group[column], marker="o", label=network_type, color=color)
            axis.set_xlabel(r"Observer fraction $\phi$")
            axis.set_ylabel(label)
        axes[0, 0].fill_between(group["phi"], group["ci95LowerFinalEpidemicFraction"],
                                group["ci95UpperFinalEpidemicFraction"], color=color, alpha=0.18)
    for axis in axes.flat:
        axis.legend(frameon=False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=300)
    plt.close(fig)
    print(f"saved: {args.output.resolve()}")


if __name__ == "__main__":
    main()
