#!/usr/bin/env python3
"""SIR/SPIRの転移点が近い理由と数値計算を日本語PDFにまとめる。"""
from pathlib import Path
import argparse
import textwrap
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--result-dir", type=Path,
                    default=ROOT/"copy/psir_pspir_observers_n100000")
args = parser.parse_args()
result_dir = args.result_dir.resolve()
output = result_dir/"sir_spir_threshold_explanation_ja.pdf"

font_path = "/System/Library/Fonts/Supplemental/Arial Unicode.ttf"
font = FontProperties(fname=font_path)
bold = FontProperties(fname=font_path, weight="bold")

thresholds = pd.read_csv(result_dir/"branching_thresholds.csv")
results = pd.read_csv(result_dir/"results.csv")

def crossing(q, column, target):
    q = q.sort_values("P")
    low = q[q[column] < target].tail(1)
    high = q[q[column] >= target].head(1)
    if low.empty or high.empty:
        return float("nan")
    x0, y0 = low.iloc[0][["P", column]]
    x1, y1 = high.iloc[0][["P", column]]
    return x0 + (target-y0)*(x1-x0)/(y1-y0)

empirical = []
for network in ["ER", "RR", "BA"]:
    for phi in [0.05, 0.10, 0.30]:
        values = []
        for model in ["SIR", "SPIR"]:
            q = results[(results.networkType == network) &
                        (results.model == model) &
                        (results.phi.round(2) == phi)]
            values.append(crossing(q, "meanRinf", 0.01))
        empirical.append([network, phi, values[0], values[1], values[1]-values[0]])

def new_page(title, subtitle=None):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.07, .95, title, fontproperties=bold, fontsize=18)
    if subtitle:
        fig.text(.07, .91, subtitle, fontproperties=font, fontsize=10, color="#444")
    return fig

def paragraph(fig, y, text, size=10.5, spacing=1.55):
    # Matplotlibは日本語を自動折返ししないため、空行と明示改行を保って整形する。
    wrapped = "\n".join(
        textwrap.fill(line, width=52, break_long_words=True,
                      break_on_hyphens=False, replace_whitespace=False)
        if line else ""
        for line in text.split("\n")
    )
    fig.text(.075, y, wrapped, fontproperties=font, fontsize=size,
             va="top", linespacing=spacing)

def add_table(fig, rows, columns, bbox, widths=None, size=9):
    ax = fig.add_axes(bbox)
    ax.axis("off")
    table = ax.table(cellText=rows, colLabels=columns, cellLoc="center",
                     colLoc="center", loc="center", colWidths=widths)
    table.auto_set_font_size(False)
    table.set_fontsize(size)
    table.scale(1, 1.45)
    for (row, col), cell in table.get_celld().items():
        cell.get_text().set_fontproperties(bold if row == 0 else font)
        if row == 0:
            cell.set_facecolor("#dbeafe")
        elif row % 2 == 0:
            cell.set_facecolor("#f5f7fa")
    return table

with PdfPages(output) as pdf:
    fig = new_page("SIRとSPIRの感染立ち上がりが近い理由",
                   "イベント駆動型Gillespieシミュレーションと分岐過程による検証")
    paragraph(fig, .855,
        "目的\n"
        "ランダムobserverを配置したER・RR・BAネットワークにおいて、SIRとSPIRの"
        "最終感染割合の立ち上がりが非常に近く見える理由を検討する。特に、これが"
        "実装ミスによるものか、共通の1辺感染確率Pに基づく理論的帰結なのかを確認する。")
    paragraph(fig, .69,
        "結論\n"
        "局所的に木構造とみなせるネットワークでは、流行初期の転移条件は1辺を感染が"
        "通過する最終確率（transmissibility）Pによって決まる。今回のSIRとSPIRはPを"
        "等しく設定しているため、一次の分岐条件から得られる理論転移点は同一になる。\n\n"
        "SPIRではP期をobserverが検知できないため、流行開始後の感染規模はSIRより大きく"
        "なる。しかし検知遅れが強く影響するのは、三角形、ループ、ハブを経由した代替経路"
        "などが存在する場合である。そのためER・RRでは転移点差が小さく、BAではやや大きい。")
    paragraph(fig, .43,
        "計算条件\n"
        "ノード数 N=100,000、平均次数約4、ランダムobserver配置、"
        "Φ=0.05, 0.10, 0.30、各条件1,000反復。observer自身は原論文どおり感染しない。\n"
        "SIRでは感染直後、SPIRではP→Iの発症直後にobserver介入を実行する。"
        "P状態は感染性を持つがobserverからは検知されない。")
    paragraph(fig, .23,
        "注意\n"
        "有限ネットワークでは転移は滑らかになるため、図から唯一の厳密な転移点を読み取る"
        "ことはできない。本資料では、理論的分岐点と、平均最終感染割合が0.01を超える"
        "操作的な立ち上がり点を区別する。")
    fig.text(.075, .055,
             "Takaguchi, Hasegawa, Yoshida, Physical Review E 90, 012807 (2014)",
             fontproperties=font, fontsize=8, color="#555")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = new_page("1. 確率過程と共通transmissibility P")
    paragraph(fig, .885,
        "シミュレーションは連続時間・イベント駆動型Gillespie法である。SIRでは感染と回復、"
        "SPIRでは感染、発症、回復を競合イベントとして扱う。感染イベントは現在存在する"
        "感染可能辺から一様に1本選ぶため、各辺が同じrateを持つ連続時間マルコフ過程と一致する。")
    fig.text(.10, .71, r"SIR:  $P_{\rm SIR}=\lambda/(\lambda+\mu)$",
             fontsize=15)
    fig.text(.10, .63,
             r"SPIR:  $P_{\rm SPIR}=1-\{\mu_1/(\lambda_1+\mu_1)\}"
             r"\{\mu_2/(\lambda_2+\mu_2)\}$", fontsize=14)
    paragraph(fig, .54,
        "今回の条件は μ=μ₁=μ₂=1、λ₁=λ₂である。指定したPに対して、\n"
        "SIR：λ=P/(1−P)\n"
        "SPIR：λ₁=λ₂=1/√(1−P)−1\n"
        "を使用した。したがって感染状態の時間構造は異なるが、各隣接Sを最終的に感染させる"
        "周辺確率Pは等しい。")
    paragraph(fig, .34,
        "SPIRではP期とI期という2回の感染機会があるため、同じPに揃えたときの各段階のλは"
        "SIRのλより小さい。また、SPIRの感染期間は2段階の和であり、個体ごとの感染期間分布や"
        "複数辺への感染の相関はSIRと異なる。この違いは大流行確率や最終感染規模を変え得るが、"
        "局所木近似における一次の平均分岐条件は平均transmissibility Pで決まる。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = new_page("2. 分岐過程から求める理論転移点")
    paragraph(fig, .885,
        "感染初期には感染者が少なく、感染経路同士の衝突を無視できる。このとき、辺を1本"
        "たどって到達したノードが持つ、侵入元を除いた平均隣人数は次式で与えられる。")
    fig.text(.18, .74,
             r"$\kappa=(\langle k^2\rangle-\langle k\rangle)/\langle k\rangle$",
             fontsize=17)
    paragraph(fig, .66,
        "ランダムに選ばれた到達先がnon-observerである確率は1−Φ、その辺を感染が通過する"
        "確率はPである。したがって流行初期の平均分岐数は")
    fig.text(.20, .54, r"$R_{\rm branch}=P(1-\Phi)\kappa$", fontsize=18)
    paragraph(fig, .47, "となる。転移条件 Rbranch=1 を解くと、")
    fig.text(.22, .38, r"$P_c=1/\{(1-\Phi)\kappa\}$", fontsize=20)
    paragraph(fig, .29,
        "を得る。この式にはSIRかSPIRかという感染段階の名称は現れない。両モデルのPが同じなら、"
        "局所木近似での理論転移点も同じである。これは『時間発展が同じ』ことを意味しない。"
        "転移点より上での曲線、大流行確率、感染継続時間、最終感染規模は異なり得る。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = new_page("3. observerの検知遅れが転移点に効きにくい理由")
    paragraph(fig, .885,
        "原論文のobserverは最初から感染しない。局所木構造で感染者Aがobserver Oに隣接して"
        "いても、感染はOを通過してBやCへ進めない。")
    fig.text(.22, .72, "A ── O ── B\n     │\n     C",
             fontproperties=font, fontsize=22, family="monospace")
    paragraph(fig, .57,
        "この場合、OがBとCを早く免疫化しても遅く免疫化しても、A側からOを越える感染経路は"
        "もともと存在しない。したがって木構造の一次分岐では、observerの主要効果は感染不能"
        "ノードとして枝を切ることであり、検知時刻の差は転移条件に入りにくい。")
    paragraph(fig, .40,
        "一方、三角形やループによってBやCへ別経路から到達できる場合、免疫化の時刻が重要になる。"
        "SIRではI発生直後に遮断できるが、SPIRではP期に別経路へ感染を広げてから発症・検知される"
        "可能性がある。この効果はクラスタリングが高いネットワーク、代替経路が多いネットワーク、"
        "ハブを含むネットワークで大きくなる。")
    paragraph(fig, .19,
        "したがって予想は、転移点差が RR ≲ ER < BA < 高クラスタリングnetwork となり、"
        "転移点より上の最終感染規模ではSPIR>SIRとなる、というものである。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = new_page("4. 10万ノードネットワークの理論転移点")
    moment_rows = []
    for network in ["ER", "RR", "BA"]:
        q = thresholds[thresholds.networkType == network].iloc[0]
        moment_rows.append([network, f"{q.meanDegree:.5f}",
                            f"{q.meanSquaredDegree:.5f}", f"{q.meanExcessDegree:.5f}"])
    add_table(fig, moment_rows,
              ["Network", "<k>", "<k²>", "κ"], [.09, .68, .82, .18],
              [.20, .25, .25, .25], 10)
    theory_rows = []
    for network in ["ER", "RR", "BA"]:
        for phi in [0.05, 0.10, 0.30]:
            q = thresholds[(thresholds.networkType == network) &
                           (thresholds.phi.round(2) == phi)].iloc[0]
            theory_rows.append([network, f"{phi:.2f}", f"{q.criticalP:.4f}",
                                "SIR=SPIR"])
    add_table(fig, theory_rows,
              ["Network", "Φ", "理論 Pc", "モデル"], [.09, .20, .82, .42],
              [.25, .18, .25, .25], 9)
    paragraph(fig, .15,
        "BAのモーメント近似値は、小さな巨大感染成分が理論上初めて存在可能になる点である。"
        "BAは次数不均一性・有限サイズ・次数相関の影響が強いため、図で肉眼的に確認できる"
        "立ち上がりとは大きく異なることがある。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = new_page("5. シミュレーション上の見かけの立ち上がり")
    paragraph(fig, .885,
        "有限サイズでの操作的基準として、平均最終感染割合 <R∞> が0.01を超えるPを、"
        "刻み幅0.05の隣接点間で線形補間した。これは真の熱力学的転移点ではなく、"
        "10万ノード中平均1,000ノードが感染する位置を表す。")
    empirical_rows = [[n, f"{p:.2f}", f"{s:.3f}", f"{sp:.3f}", f"{delta:+.3f}"]
                      for n, p, s, sp, delta in empirical]
    add_table(fig, empirical_rows,
              ["Network", "Φ", "SIR", "SPIR", "SPIR−SIR"],
              [.06, .34, .88, .45], [.20, .14, .20, .20, .24], 9)
    paragraph(fig, .24,
        "負の差はSPIRの方が小さいPで立ち上がることを示す。ERでは差がおよそ0.002～0.006、"
        "RRではほぼ0～0.004であり、P刻み0.05の図では同一点に見える。BAではΦ=0.30で"
        "約0.021の差があり、observerの検知遅れによる早い立ち上がりが比較的明確である。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = new_page("6. 解釈と教授への説明要旨")
    paragraph(fig, .88,
        "結果は予想と矛盾していない\n"
        "SPIRはobserverの反応が遅いため、同じPでも最終感染規模が大きく、操作的立ち上がりも"
        "多くの条件でわずかに早い。しかしER・RRでは局所木構造が支配的なので、検知遅れは"
        "一次の分岐転移をほとんど動かさない。")
    paragraph(fig, .70,
        "教授への説明例\n"
        "『SIRとSPIRで転移点が近いのは、両モデルの1辺あたりtransmissibility Pを等しく"
        "設定しているためです。局所木近似では初期分岐数は"
        "P(1−Φ)(<k²>−<k>)/<k>となり、P期とI期の時間的内訳は一次の転移条件に入りません。"
        "SPIRの検知遅れはループを介した代替感染経路や流行開始後の非線形過程に影響するため、"
        "最終感染規模はSIRより大きくなります。数値的にもSPIRの見かけの立ち上がりは少し"
        "早いですが、ER・RRでは差が0.01未満なのでP刻み0.05では同じに見えます。』")
    paragraph(fig, .41,
        "今後の確認\n"
        "・転移点付近だけP刻みを0.005～0.01にする。\n"
        "・平均R∞だけでなく、大流行確率、平均有限クラスターサイズ、susceptibilityを測る。\n"
        "・Nを複数変えて有限サイズスケーリングを行う。\n"
        "・高クラスタリングnetworkを加え、検知遅れによる転移点差を検証する。\n"
        "・SIR/SPIRで同一network・observer配置を用い、不確実性をbootstrap等で評価する。")
    paragraph(fig, .18,
        "参照データ\n"
        "branching_thresholds.csv：実ネットワークの次数モーメントと理論Pc\n"
        "results.csv：N=100,000、各条件1,000反復の集計結果")
    fig.text(.075, .055, "作成日：2026年10月23日", fontproperties=font,
             fontsize=8, color="#555")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

print(output)
