#!/usr/bin/env python3
"""SIRQ の時系列 CSV を読み、状態別人数と割合を PNG/PDF に図示する。"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

# ターミナルから実行しても画面を必要としない描画バックエンドを使う。
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


STATE_COLUMNS = ["S1", "S2", "I", "Q", "R"]
COLORS = {
    "S1": "#4C78A8",
    "S2": "#72B7B2",
    "I": "#E45756",
    "Q": "#F2CF5B",
    "R": "#79706E",
}
LABELS = {
    "S1": "S1 (susceptible)",
    "S2": "S2 (monitoring)",
    "I": "I (infected)",
    "Q": "Q (quarantined)",
    "R": "R (recovered)",
}


def read_result(path: Path) -> pd.DataFrame:
    """CSVを読み込み、必要な列と値が揃っているか検査する。"""
    frame = pd.read_csv(path)
    required = ["time", *STATE_COLUMNS]
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise ValueError(f"CSV に必要な列がありません: {', '.join(missing)}")
    if frame.empty:
        raise ValueError("CSV にデータ行がありません")
    if (frame[STATE_COLUMNS] < 0).any().any():
        raise ValueError("状態別人数に負の値があります")
    return frame


def plot_result(frame: pd.DataFrame, output: Path, title: str) -> None:
    """上段に人数、下段に全人口に対する割合を描画して保存する。"""
    # 友人の既存ノートブックと同じ基本スタイルを引き継ぐ。
    plt.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 12,
        "axes.labelsize": 13,
        "axes.titlesize": 15,
        "legend.fontsize": 10,
        "grid.color": "gray",
        "grid.linestyle": ":",
        "grid.linewidth": 0.5,
    })

    population = frame.loc[0, STATE_COLUMNS].sum()
    if population <= 0:
        raise ValueError("総人口が 0 です")

    fig, axes = plt.subplots(2, 1, figsize=(9, 9), sharex=True,
                             constrained_layout=True)
    for state in STATE_COLUMNS:
        # イベント間では人数が一定なので、階段状の線がモデルに対応する。
        axes[0].step(frame["time"], frame[state], where="post",
                     color=COLORS[state], label=LABELS[state], linewidth=2)
        axes[1].step(frame["time"], frame[state] / population, where="post",
                     color=COLORS[state], label=LABELS[state], linewidth=2)

    axes[0].set_title(title)
    axes[0].set_ylabel("Number of people")
    axes[1].set_ylabel("Fraction of population")
    axes[1].set_xlabel("Time")
    axes[1].set_ylim(0, 1)
    for axis in axes:
        axis.grid(True)
        axis.legend(ncol=3, frameon=False)

    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="S1/S2-SIRQ の結果を図示します")
    parser.add_argument("input", nargs="?", type=Path,
                        default=Path("out/sirq/timeseries.csv"),
                        help="入力CSV（既定: out/sirq/timeseries.csv）")
    parser.add_argument("-o", "--output", type=Path,
                        default=Path("out/sirq/timeseries.png"),
                        help="出力画像。拡張子は png または pdf")
    parser.add_argument("--title", default="S1/S2 SIRQ simulation")
    args = parser.parse_args()

    frame = read_result(args.input)
    plot_result(frame, args.output, args.title)
    print(f"図を保存しました: {args.output.resolve()}")


if __name__ == "__main__":
    main()
