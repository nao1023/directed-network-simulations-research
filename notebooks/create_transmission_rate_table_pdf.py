#!/usr/bin/env python3
"""等transmissibility比較で使用したrate一覧を日本語PDFとして出力する。"""
from pathlib import Path
import argparse
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument(
    "--output", type=Path,
    default=ROOT / "copy/psir_pspir_observers_n100000/transmission_rate_table.pdf")
args = parser.parse_args()
output = args.output.resolve()
output.parent.mkdir(parents=True, exist_ok=True)

font_path = "/System/Library/Fonts/Supplemental/Arial Unicode.ttf"
font = FontProperties(fname=font_path)
bold = FontProperties(fname=font_path, weight="bold")

probabilities = [i / 20 for i in range(19)]
rows = []
for probability in probabilities:
    sir_lambda = probability / (1.0 - probability)
    spir_lambda = 1.0 / math.sqrt(1.0 - probability) - 1.0
    rows.append([
        f"{probability:.2f}", f"{sir_lambda:.4f}", "1.0",
        f"{spir_lambda:.4f}", f"{spir_lambda:.4f}", "1.0", "1.0"
    ])

with PdfPages(output) as pdf:
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.08, .94, "SIR・SPIR比較で使用したパラメータ",
             fontproperties=bold, fontsize=18)
    fig.text(.08, .885,
             "共通の1辺感染確率 P を横軸にしたシミュレーション設定",
             fontproperties=font, fontsize=12)
    body = (
        "SIRでは感染率を λ、回復率を μ とする。今回の計算では μ=1 と固定した。\n\n"
        "SPIRでは、S→Pの感染を起こすP状態の感染率を λ₁、I状態の感染率を λ₂、\n"
        "P→Iの発症率を μ₁、I→Rの回復率を μ₂ とした。今回の条件は\n"
        "λ₁=λ₂、μ₁=μ₂=1 である。P状態とI状態はいずれも感染性を持つ。\n\n"
        "SIRとSPIRで1本の辺を最終的に感染が通過する確率を同じPに揃えるため、\n"
        "両モデルで異なるλを使用する。"
    )
    fig.text(.08, .77, body, fontproperties=font, fontsize=11, linespacing=1.6)
    fig.text(.10, .58, r"SIR:   $P=\lambda/(\lambda+\mu)$,     "
             r"$\lambda=P/(1-P)$  ($\mu=1$)", fontsize=14)
    fig.text(.10, .50, r"SPIR:  $P=1-[1/(\lambda+1)]^2$,     "
             r"$\lambda_1=\lambda_2=1/\sqrt{1-P}-1$", fontsize=14)
    note = (
        "注意：μ、μ₁、μ₂はPから計算した値ではなく、実験条件として1に固定している。\n"
        "SPIRはP期とI期の2段階で感染機会を持つため、同じPに揃えると各段階の\n"
        "感染率 λ₁=λ₂ はSIRのλより小さくなる。"
    )
    fig.text(.08, .37, note, fontproperties=font, fontsize=11, linespacing=1.6)
    fig.text(.08, .19, "平均滞在時間", fontproperties=bold, fontsize=13)
    fig.text(.10, .13,
             "SIR感染期間：1/μ = 1\nSPIR感染期間：1/μ₁ + 1/μ₂ = 2",
             fontproperties=font, fontsize=11, linespacing=1.5)
    fig.text(.08, .05, "作成対象：N=100,000、ランダムobserver比較",
             fontproperties=font, fontsize=9, color="#555555")
    plt.axis("off")
    pdf.savefig(fig)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    ax.axis("off")
    ax.set_title("Pから計算した感染率と固定した遷移率の一覧",
                 fontproperties=bold, fontsize=17, pad=20)
    columns = ["P", "SIR λ", "SIR μ", "SPIR λ₁", "SPIR λ₂", "SPIR μ₁", "SPIR μ₂"]
    table = ax.table(cellText=rows, colLabels=columns, cellLoc="center",
                     colLoc="center", loc="upper center",
                     colWidths=[.10, .14, .12, .15, .15, .15, .15])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 1.65)
    for (row, col), cell in table.get_celld().items():
        cell.get_text().set_fontproperties(bold if row == 0 else font)
        if row == 0:
            cell.set_facecolor("#dbeafe")
        elif row % 2 == 0:
            cell.set_facecolor("#f5f7fa")
    fig.text(.08, .055,
             "μ₁：P→Iの発症率　　μ₂：I→Rの回復率　　λ₁=λ₂：P期・I期の感染率",
             fontproperties=font, fontsize=9)
    pdf.savefig(fig)
    plt.close(fig)

print(output)
