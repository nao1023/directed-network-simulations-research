#!/usr/bin/env python3
"""Render PDFs from the standalone Mac Studio CSV/checkpoint outputs."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mac-studio"
COLORS = {"SIR": "#222222", "SPIR_A2": "#1769aa", "SPIR_A0_5": "#d1495b"}
LABELS = {"SIR": "SIR", "SPIR_A2": "SPIR (public α=2)", "SPIR_A0_5": "SPIR (public α=1/2)"}


def rows(path: Path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def verified(path: Path, expected: int | None = None, expected_min: int | None = None):
    markers = list(path.rglob("CELL_VERIFIED.json"))
    if expected is not None and len(markers) != expected:
        raise RuntimeError(f"{path}: expected {expected} verified cells, found {len(markers)}")
    if expected_min is not None and len(markers) < expected_min:
        raise RuntimeError(f"{path}: expected at least {expected_min} verified cells, found {len(markers)}")
    if not markers:
        raise RuntimeError(f"no completed cells found under {path}")
    root = path.parent
    settings = json.loads((root / "SETTINGS.json").read_text())
    status = json.loads((root / "RUN_STATUS.json").read_text())
    fingerprint = settings["source_fingerprint"]
    if status.get("source_fingerprint") != fingerprint:
        raise RuntimeError(f"source fingerprint mismatch in {root}")
    for marker_path in markers:
        marker = json.loads(marker_path.read_text())
        summary = marker_path.parent / "summary.csv"
        digest = hashlib.sha256(summary.read_bytes()).hexdigest()
        if marker.get("source_fingerprint") != fingerprint or marker.get("summarySHA") != digest:
            raise RuntimeError(f"cell summary integrity check failed: {marker_path}")
    return markers


def pooled_metrics(records):
    n = sum(int(x["runs"]) for x in records)
    mean = sum(float(x["meanR"]) * int(x["runs"]) for x in records) / n
    second = sum((float(x["meanR"]) ** 2 * (1 + float(x["Delta_R"]) ** 2)) * int(x["runs"])
                 for x in records) / n
    delta = math.sqrt(max(0.0, second - mean * mean)) / mean if mean else float("nan")
    large = sum(int(x["largeRuns"]) for x in records)
    r_large = (sum(float(x["Rlarge"]) * int(x["largeRuns"]) for x in records if x["Rlarge"])
               / large) if large else float("nan")
    return dict(meanR=mean, Delta_R=delta, pLarge=large / n, Rlarge=r_large,
                largeRuns=large, runs=n)


def render_tf():
    root = OUT / "tf"
    verified(root / "raw", expected_min=6300)
    if json.loads((root / "RUN_STATUS.json").read_text())["verified_trial_memberships"] < 63_000_000:
        raise RuntimeError("T-f production trial count is incomplete")
    grouped = defaultdict(list)
    for row in rows(root / "summary.csv"):
        if row["definition"] != "total":
            continue
        key = (row["model"], int(round(float(row["phi"]) * 100)), float(row["T"]))
        grouped[key].append(row)
    keys = sorted(grouped)
    t_values = sorted({k[2] for k in keys})
    f_values = sorted({k[1] for k in keys})
    model = "SPIR_A2"
    z = np.full((len(f_values), len(t_values)), np.nan)
    graph_peaks = defaultdict(dict)
    for key, records in grouped.items():
        values = pooled_metrics(records)
        name, phi, t = key
        if name == model:
            z[f_values.index(phi), t_values.index(t)] = values["Rlarge"]
        for record in records:
            graph_peaks[(name, phi)].setdefault(int(record["rep"]), []).append((t, float(record["Delta_R"])))
    fig, axes = plt.subplots(2, 1, figsize=(10, 10), constrained_layout=True)
    mesh = axes[0].pcolormesh(t_values, [x / 100 for x in f_values], z, shading="nearest", cmap="viridis")
    axes[0].set(title="ER, N=100,000: large-outbreak size (SPIR public α=2)", xlabel="Transmissibility T", ylabel="Observer fraction f")
    fig.colorbar(mesh, ax=axes[0], label=r"$r_L=E[R/N\mid R>\sqrt{N}]$")
    for name in COLORS:
        xs, ys, errors = [], [], []
        for phi in f_values:
            per_graph = []
            for measurements in graph_peaks.get((name, phi), {}).values():
                measurements = [(t, d) for t, d in measurements if math.isfinite(d)]
                if measurements: per_graph.append(max(measurements, key=lambda q: q[1])[0])
            if per_graph:
                xs.append(phi / 100); ys.append(float(np.mean(per_graph)))
                errors.append(float(np.std(per_graph, ddof=1) / math.sqrt(len(per_graph))) if len(per_graph) > 1 else 0)
        axes[1].errorbar(xs, ys, yerr=errors, marker="o", capsize=2, color=COLORS[name], label=LABELS[name])
    theory_f = np.linspace(0, .268, 100)
    theory_t = np.exp(4 * theory_f) / (4 * (1 - theory_f))
    axes[1].plot(theory_f, theory_t, color=COLORS["SIR"], ls="--", alpha=.6, label="SIR analytical reference")
    axes[1].set(title="Measured variability-peak locations (coarse and refined measured T only)", xlabel="Observer fraction f", ylabel="T at maximum measured ΔR")
    axes[1].legend()
    axes[1].grid(alpha=.25)
    target = root / "ER_Tf_phase_map_N100000.pdf"
    fig.savefig(target); plt.close(fig)
    print(target)


def render_fig2():
    root = OUT / "fig2"
    verified(root / "raw", expected=1344)
    if json.loads((root / "RUN_STATUS.json").read_text())["verified_trial_memberships"] != 1_344_000:
        raise RuntimeError("Fig.2 production trial count is incomplete")
    data = list(rows(root / "summary.csv"))
    pages = []
    for definition in ("nonQ", "total"):
        for k in (4, 8):
            for phi in (10, 30):
                selected = [r for r in data if r["definition"] == definition and int(r["degree"]) == k]
                # f values are serialized as 0.100 and 0.300.
                selected = [r for r in selected if abs(float(r["phi"]) - phi / 100) < 1e-8]
                if not selected:
                    continue
                fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
                metrics = [("Rlarge", r"$R_L/N$"), ("pLarge", r"$P_L$"), ("meanR", r"$R_{av}/N$"), ("Delta_R", r"$\Delta_R$")]
                for ax, (metric, ylabel) in zip(axes.flat, metrics):
                    for name in COLORS:
                        series = sorted((float(r["T"]), float(r[metric]) / (int(r["N"]) if metric == "meanR" else 1))
                                        for r in selected if r["model"] == name and r[metric] not in ("", "nan"))
                        if series:
                            ax.plot([x for x, _ in series], [y for _, y in series], marker=".", ms=2,
                                    lw=.8, color=COLORS[name], label=LABELS[name])
                    ax.set(xlabel="T", ylabel=ylabel); ax.grid(alpha=.2)
                axes[0, 0].set_title(f"ER mean degree {k}, f={phi/100:.1f}, {definition}")
                axes[0, 0].legend(fontsize=8)
                pages.append(fig)
    if len(pages) != 8:
        raise RuntimeError(f"Fig.2 PDF requires 8 data pages; got {len(pages)}")
    target = root / "ER_Fig2_N100000_mac_studio.pdf"
    with PdfPages(target) as pdf:
        fig = plt.figure(figsize=(11, 8.5)); fig.text(.08, .88, "ER Fig.2-style comparison, N=100,000", fontsize=20, weight="bold")
        fig.text(.08, .76, "Eight parameter panels show four observables for both infection-size definitions.\n"
                 "ER mean degree 4/8; observer fraction f=0.1/0.3; SIR and SPIR public duration ratios α=2, 1/2.\n"
                 "Large outbreaks use the operational threshold R>√N. Curves join measured points only.", fontsize=13)
        pdf.savefig(fig); plt.close(fig)
        for fig in pages: pdf.savefig(fig); plt.close(fig)
    print(target)


def render_scaling():
    root = OUT / "scaling"
    verified(root / "raw", expected=800)
    if json.loads((root / "RUN_STATUS.json").read_text())["verified_trial_memberships"] != 8_000_000:
        raise RuntimeError("selected-T scaling production trial count is incomplete")
    fingerprint = json.loads((root / "SETTINGS.json").read_text())["source_fingerprint"]
    ns = (10000, 20000, 40000, 80000)
    distributions = {}
    for n in ns:
        for phi in (10, 30):
            hist = np.zeros(n + 1, dtype=np.int64)
            for rep in range(100):
                d = root / f"raw/N{n}/ER4_rep{rep:03d}/f{phi:02d}/SPIR_A2/T{(.315 if phi == 10 else .46774583):.6f}"
                for offset in range(0, 10000, 1000):
                    p = d / f"trials_{offset:06d}.bin"
                    raw_bytes = p.read_bytes()
                    proof = Path(str(p) + ".sha256").read_text().splitlines()
                    if len(proof) < 2 or hashlib.sha256(raw_bytes).hexdigest() != proof[0] or proof[1] != fingerprint:
                        raise RuntimeError(f"trial chunk checksum mismatch: {p}")
                    raw = np.frombuffer(raw_bytes, dtype=">i4")
                    if raw.size != 2000:
                        raise RuntimeError(f"wrong trial chunk length: {p}")
                    values = raw[0::2]
                    if np.any(values < 1) or np.any(values > n):
                        raise RuntimeError(f"invalid R_total in {p}")
                    hist += np.bincount(values, minlength=n + 1)
            if hist.sum() != 1_000_000:
                raise RuntimeError(f"expected 1,000,000 samples, got {hist.sum()} for N={n}, f={phi/100}")
            distributions[(n, phi)] = hist
    dist_path = root / "infection_size_distribution.csv"
    with dist_path.open("w", newline="") as stream:
        writer = csv.writer(stream); writer.writerow(["N", "f", "S", "count", "P_S"])
        for (n, phi), hist in distributions.items():
            for s in np.flatnonzero(hist): writer.writerow([n, phi / 100, int(s), int(hist[s]), hist[s] / hist.sum()])
    target = root / "ER_SPIR2_selected_Tc_scaling_N10000-80000.pdf"
    with PdfPages(target) as pdf:
        for phi in (10, 30):
            fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
            for n in ns:
                hist = distributions[(n, phi)]; s = np.flatnonzero(hist); prob = hist[s] / hist.sum()
                keep = s > 0
                axes[0].scatter(s[keep], prob[keep], s=5, label=f"N={n}")
                x = s[keep] / n ** (2 / 3); y = s[keep] ** 1.5 * prob[keep]
                axes[1].scatter(x, y, s=5, label=f"N={n}")
            axes[0].set(xscale="log", yscale="log", xlabel="Infection size S", ylabel="P(S)", title="Ordinary unconditional distribution")
            axes[1].set(xscale="log", yscale="log", xlabel=r"$S/N^{2/3}$", ylabel=r"$S^{3/2}P(S)$", title="Finite-size scaling")
            for ax in axes: ax.grid(alpha=.2); ax.legend()
            fig.suptitle(f"ER mean degree 4, SPIR public α=2, f={phi/100:.1f}, selected T_c")
            pdf.savefig(fig); plt.close(fig)
    print(target)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("job", choices=("tf", "fig2", "scaling", "all"), nargs="?", default="all")
    args = parser.parse_args()
    jobs = ("tf", "fig2", "scaling") if args.job == "all" else (args.job,)
    for job in jobs:
        if job == "tf": render_tf()
        elif job == "fig2": render_fig2()
        else: render_scaling()


if __name__ == "__main__":
    main()
