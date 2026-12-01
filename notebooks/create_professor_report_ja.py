#!/usr/bin/env python3
"""教授からの指摘4点に答える、提出用日本語PDFを生成する。"""
from __future__ import annotations

from datetime import date
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
COPY = ROOT / "copy"
OUT = COPY / "professor_report" / "observer_model_validation_report_ja.pdf"


def jpfont() -> FontProperties:
    candidates = [
        Path("/System/Library/Fonts/Supplemental/Arial Unicode.ttf"),
        Path("/System/Library/Fonts/Hiragino Sans GB.ttc"),
    ]
    for path in candidates:
        if path.exists():
            return FontProperties(fname=str(path))
    raise FileNotFoundError("日本語フォントが見つかりません")


FONT = jpfont()


def add_wrapped(fig, x: float, y: float, text: str, size=11.5, width=57,
                line_height=0.027, color="black", weight="normal") -> float:
    """日本語を文字数で折り返し、次に使用できるy座標を返す。"""
    lines: list[str] = []
    for paragraph in text.split("\n"):
        if not paragraph:
            lines.append("")
        else:
            lines.extend(textwrap.wrap(paragraph, width=width,
                                       break_long_words=True,
                                       break_on_hyphens=False))
    fig.text(x, y, "\n".join(lines), fontproperties=FONT, fontsize=size,
             va="top", color=color, weight=weight, linespacing=1.38)
    return y - line_height * max(1, len(lines))


def heading(fig, title: str, subtitle: str | None = None) -> float:
    fig.text(.07, .955, title, fontproperties=FONT, fontsize=20,
             weight="bold", va="top")
    y = .91
    if subtitle:
        y = add_wrapped(fig, .07, y, subtitle, size=10.5, width=72,
                        line_height=.024, color="#444444") - .008
    return y


def footer(fig, number: int) -> None:
    fig.text(.07, .025, "Observer model 検証報告", fontproperties=FONT,
             fontsize=8.5, color="#666666")
    fig.text(.93, .025, str(number), fontproperties=FONT,
             fontsize=8.5, color="#666666", ha="right")


def text_page(pdf, number: int, title: str, blocks: list[tuple[str, str]]) -> None:
    fig = plt.figure(figsize=(8.27, 11.69))
    y = heading(fig, title)
    for label, body in blocks:
        fig.text(.075, y, label, fontproperties=FONT, fontsize=13,
                 weight="bold", va="top", color="#174a7e")
        y -= .036
        y = add_wrapped(fig, .085, y, body, width=61) - .024
    footer(fig, number)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def cover(pdf) -> None:
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.5, .78, "ネットワーク上のSIR感染過程と\nObserver介入の検証",
             fontproperties=FONT, fontsize=25, weight="bold", ha="center",
             va="center", linespacing=1.5)
    fig.text(.5, .65,
             "理論転移点・高口論文再現・クラスタリング依存性",
             fontproperties=FONT, fontsize=15, ha="center", color="#174a7e")
    fig.text(.5, .57, "教授からの指摘事項に対する検証報告",
             fontproperties=FONT, fontsize=13, ha="center")
    fig.text(.5, .47,
             "対象モデル：連続時間Markov SIR\n"
             "ネットワーク：ER、次数4 random regular graph、ER由来clustered graph\n"
             "主要指標：最終感染割合 R∞、巨大連結成分、observer残存LCC U",
             fontproperties=FONT, fontsize=11.5, ha="center", va="top",
             linespacing=1.7)
    fig.text(.5, .20, f"作成日：{date.today().isoformat()}",
             fontproperties=FONT, fontsize=11, ha="center")
    fig.text(.5, .14,
             "Takaguchi, Hasegawa, Yoshida, Phys. Rev. E 90, 012807 (2014) に基づく",
             fontproperties=FONT, fontsize=9.5, ha="center")
    footer(fig, 1)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def theory_page(pdf) -> None:
    fig = plt.figure(figsize=(8.27, 11.69))
    y = heading(fig, "1. Observerなしの理論転移点",
                "目的：実装した連続時間SIRが、既知の理論転移点から立ち上がるかを確認する。")
    y = add_wrapped(fig, .075, y,
        "各SI辺の感染時計は率 λ、各感染ノードの回復時計は率 μ の指数分布に従う。"
        "感染が回復より先に起こる確率（1辺のtransmissibility）は", width=63)
    fig.text(.5, y-.015, r"$T=\frac{\lambda}{\lambda+\mu}$",
             fontsize=19, ha="center", va="top")
    y -= .085
    y = add_wrapped(fig, .075, y,
        "局所的に木構造のconfiguration modelでは、平均的な二次感染枝数が1になる点が転移点である。", width=63)
    fig.text(.5, y-.01,
             r"$T_c\frac{\langle k^2\rangle-\langle k\rangle}{\langle k\rangle}=1$",
             fontsize=17, ha="center", va="top")
    fig.text(.5, y-.075,
             r"$\lambda_c=\frac{\mu\langle k\rangle}{\langle k^2\rangle-2\langle k\rangle}$",
             fontsize=17, ha="center", va="top")
    y -= .15
    y = add_wrapped(fig, .075, y,
        "ER（Poisson次数分布）では〈k²〉=z²+z なので λc=μ/(z−1)。"
        "z=4、μ=1では λc=1/3≈0.3333 となる。次数4 RRでは〈k²〉=16なので "
        "λc=μ/(k−2)=0.5 となる。平均次数が同じでも次数分布が違えば転移点は異なる。", width=63)
    y -= .015
    y = add_wrapped(fig, .075, y,
        "数値確認：ERではN=100,000、実測平均次数3.99992、各λで1000反復を行い、"
        "有限流行規模のピークから λc≈0.335 を得た。次数4 RRの処置なし計算も、"
        "λ=0.5付近まではR∞がほぼ0で、λ=0.6から明瞭に増加した。いずれも理論値と整合する。",
        width=63)
    y -= .012
    add_wrapped(fig, .075, y,
        "有限Nでは転移は丸まり、転移点付近では早期消滅と大流行が混在する。"
        "したがって単一点のR∞だけではなく、有限流行規模、大流行確率、susceptibilityを併記する。",
        width=63, color="#7a3e00")
    footer(fig, 2)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def threshold_plot_page(pdf, threshold: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8.27, 7.0), constrained_layout=False)
    # 下部に説明文用の余白を確保し、x軸ラベルとの重なりを防ぐ。
    ax.set_position([.12, .27, .82, .53])
    z = float(threshold.meanDegree.iloc[0])
    theory = float(threshold.mu.iloc[0]) / (z - 1)
    peak = threshold.loc[threshold.meanFiniteOutbreakCount.idxmax()]
    ax.plot(threshold["lambda"], threshold.meanFiniteOutbreakCount,
            "o-", ms=3.5, lw=1.2, color="#2878b5", label="有限流行の平均感染者数")
    ax.axvline(theory, color="black", ls="--", label=f"理論値 λc={theory:.3f}")
    ax.axvline(float(peak["lambda"]), color="#d1495b", ls=":",
               label=f"数値推定 λ≈{peak['lambda']:.3f}")
    ax.set_xlabel("感染率 λ", fontproperties=FONT, fontsize=12)
    ax.set_ylabel("有限流行の平均感染者数", fontproperties=FONT, fontsize=12)
    ax.set_title("ERネットワークにおける転移点の数値確認",
                 fontproperties=FONT, fontsize=16)
    ax.grid(ls=":", alpha=.45)
    ax.legend(prop=FONT, frameon=False)
    fig.text(.07, .92, "理論値から立ち上がっているかの確認",
             fontproperties=FONT, fontsize=20, weight="bold")
    fig.text(.08, .15,
             "N=100,000、μ=1、平均次数3.99992、各λで1000反復。\n"
             "数値推定0.335は無限サイズERの理論値1/3と整合する。",
             fontproperties=FONT, fontsize=11.5, linespacing=1.5)
    footer(fig, 3)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def observer_page(pdf, fig3: pd.DataFrame) -> None:
    c0 = (fig3[fig3.targetC.eq(0)]
          .groupby(["treatment", "lambda"], as_index=False).mean(numeric_only=True))
    picks = c0[c0["lambda"].isin([.6, .8, 1.0, 1.5, 1.9])]
    pivot = picks.pivot(index="lambda", columns="treatment", values="meanRinf")
    fig = plt.figure(figsize=(8.27, 11.69))
    y = heading(fig, "2. 高口論文のObserver条件との照合")
    y = add_wrapped(fig, .075, y,
        "再現条件はN=10,000、次数4 RR、μ=1、observer割合φ=0.1、random placement、"
        "10ネットワーク、各条件1000初期seedである。Observerは感染せず、隣接ノードが感染した直後に作動し、"
        "感染したノード自身を除く感受性隣接ノードを、次のGillespieイベント前に免疫化する。", width=63)
    y -= .02
    fig.text(.075, y, "C≈0における平均最終感染割合 R∞", fontproperties=FONT,
             fontsize=13, weight="bold", color="#174a7e")
    y -= .04
    rows = [[f"{lam:.1f}", f"{row.NONE:.4f}", f"{row.VACCINATION:.4f}", f"{row.OBSERVER:.4f}"]
            for lam, row in pivot.iterrows()]
    ax = fig.add_axes([.10, y-.245, .80, .24]); ax.axis("off")
    table = ax.table(cellText=rows,
                     colLabels=["λ", "処置なし", "random vaccination", "observer"],
                     cellLoc="center", colLoc="center", loc="center")
    table.auto_set_font_size(False); table.set_fontsize(10.5); table.scale(1, 1.55)
    for cell in table.get_celld().values():
        cell.get_text().set_fontproperties(FONT)
    y -= .30
    y = add_wrapped(fig, .075, y,
        "結果は、処置なし＞random vaccination＞observerの順にR∞が小さい。"
        "また、局所木構造ではobserverとvaccinationの立ち上がり位置が近く、"
        "転移点より上ではobserverの追加免疫化により最終規模がさらに減る。"
        "これは元論文Fig.3の順序と機構に一致する。", width=63)
    y -= .015
    y = add_wrapped(fig, .075, y,
        "C=0.5、λ=2.0では、処置なし0.5851、vaccination 0.2504、observer 0.0332だった。"
        "高Cほどobserverの効果が強くなるという論文の主要結果を再現した。", width=63)
    y -= .015
    add_wrapped(fig, .075, y,
        "再現性の表現：公開条件、曲線順序、転移位置、定性的傾向は一致した。"
        "ただし元論文の乱数seedと全点の元数値表は公開されていないため、"
        "『完全一致』ではなく『公開条件に基づく統計的再現』と記述する。",
        width=63, color="#7a3e00")
    footer(fig, 4)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def image_page(pdf, image_path: Path, title: str, caption: str, number: int) -> None:
    image = plt.imread(image_path)
    fig = plt.figure(figsize=(8.27, 11.69))
    heading(fig, title)
    ax = fig.add_axes([.055, .25, .89, .58]); ax.imshow(image); ax.axis("off")
    add_wrapped(fig, .075, .20, caption, width=65, size=10.8)
    footer(fig, number)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def clustering_page(pdf, cdata: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(8.27, 11.69))
    y = heading(fig, "3. RRを始点とした理由とER追加検証")
    y = add_wrapped(fig, .075, y,
        "元論文が次数4 RRを使った理由は、全ノードの次数を4に固定し、次数分布を変えずにCだけの効果を比較するためである。"
        "したがってRRには明確な実験上の理由がある。ER実験はRRの置き換えではなく、Poisson次数分布でも結論が成立するかを調べる追加検証と位置づける。",
        width=63)
    y -= .018
    y = add_wrapped(fig, .075, y,
        "ER追加実験：N=100,000、平均次数約4、次数保存2-edge swap、self-loop・多重辺禁止、"
        "Cを増やす交換だけを採用し、各目標Cで最大2億回試行した。", width=63)
    y -= .012
    ax = fig.add_axes([.12, y-.31, .76, .29]); ax.axis("off")
    rows = [[f"{r.targetC:.2f}", f"{r.actualC:.6f}", f"{r.lccFraction:.5f}",
             f"{r.meanObserverResidualLcc:.5f}"] for r in cdata.itertuples()]
    table = ax.table(cellText=rows,
                     colLabels=["目標C", "実測C", "元LCC", "observer後 U"],
                     cellLoc="center", colLoc="center", loc="center")
    table.auto_set_font_size(False); table.set_fontsize(9.8); table.scale(1, 1.35)
    for cell in table.get_celld().values(): cell.get_text().set_fontproperties(FONT)
    y -= .36
    y = add_wrapped(fig, .075, y,
        "到達範囲は実測C≈0～0.129だった。目標0.15以上は最大試行数でも未到達である。"
        "これは現在の探索法で到達した上限であり、ER次数列の数学的最大Cを証明するものではない。",
        width=63, color="#7a3e00")
    y -= .018
    add_wrapped(fig, .075, y,
        "また、現在の各点は別々のER実現から作られた1ネットワークずつである。"
        "厳密なC効果の比較には、同一ERを段階的にcluster化し、さらに複数のnetwork instanceで"
        "平均と95%信頼区間を求める必要がある。", width=63)
    footer(fig, 6)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def interpretation_page(pdf) -> None:
    text_page(pdf, 8, "4. 測定量の理由・事前予想・結果の解釈", [
        ("なぜ巨大連結成分を測るのか",
         "感染率が十分大きい極限では、感染は構造的に到達可能な範囲へ広がる。"
         "元ネットワークのLCCは最大流行可能範囲を表す。Observerのegocentric networkで"
         "感染に利用できない辺を除去した後のLCCをUとすると、Uはobserver配置後の最大感染範囲を"
         "近似する構造指標になる。確率的な感染計算と構造的な抑制効果を分けて評価できる。"),
        ("図を出す前の予想",
         "次数保存swapなので、元ネットワークのLCCはCを増やしてもほぼ一定と予想した。"
         "一方、高Cではobserverの隣人同士の辺、すなわち三角形が多い。observerが検知すると"
         "これらの感染経路が利用できなくなるため、observer後のUはCとともに減少すると予想した。"),
        ("実際の結果",
         "実測Cが約0から約0.129へ増えると、元LCCは0.98096から約0.9794でほぼ一定だった。"
         "Uは0.87332から約0.8613へ減少した。したがって、元の連結性をほぼ保ったまま、"
         "observer適用後の感染可能構造が縮小するという事前予想と定性的に一致した。"),
        ("予想と異なった点",
         "Cを0.3まで動かせると想定したが、実際には約0.129で頭打ちになった。"
         "平均次数4の疎なER次数列、次数完全保存、単調改善だけを許すランダム2-edge swapにより、"
         "高Cで受理可能な交換が極端に少なくなったためと考えられる。ただし理論上限ではない。"),
    ])


def final_page(pdf) -> None:
    text_page(pdf, 9, "結論・限界・次に行う検証", [
        ("結論",
         "(1) ObserverなしのERとRRはいずれも既知の理論転移点と整合した。"
         "(2) 高口論文の公開設定で、observerによるR∞低下と高Cでの効果増大を統計的に再現した。"
         "(3) RRはC以外を固定するための合理的な選択であり、ERは頑健性確認として追加した。"
         "(4) C–LCC実験は、元LCCがほぼ一定でUが低下するという事前予想と整合した。"),
        ("現時点の限界",
         "元論文の未公開seedのため点ごとの完全一致は保証できない。ER由来clustered graphは"
         "1 network instanceであり、各目標Cで異なるER実現を使っている。到達Cも約0.129までである。"
         "したがって、現結果から高C領域や厳密な因果関係を断定しない。"),
        ("優先する追加検証",
         "同一ERネットワークを段階的にcluster化してスナップショットを保存する。"
         "10個以上のnetwork instanceを用い、LCC、U、R∞の平均・標準偏差・95%信頼区間を示す。"
         "論文EPSをdigitizeし、Fig.3各点との差とRMSEを計算する。"
         "平均局所Cに加えてtransitivity、成分数、第2成分サイズ、平均最短路長も記録する。"),
        ("主要参考文献",
         "Takaguchi, Hasegawa, Yoshida (2014), “Suppressing epidemics on networks by exploiting observer nodes,” Physical Review E 90, 012807.\n"
         "Configuration modelの転移条件は、連続時間SIRをbond percolationのtransmissibilityへ写像して評価した。"),
    ])


def main() -> None:
    threshold = pd.read_csv(COPY / "transition_analysis" / "er_threshold_scan.csv")
    fig3 = pd.read_csv(COPY / "paper_exact" / "data" / "figure3_summary.csv")
    cdata = pd.read_csv(COPY / "requested_variant" / "data" / "c_vs_lcc.csv")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(OUT) as pdf:
        cover(pdf)
        theory_page(pdf)
        threshold_plot_page(pdf, threshold)
        observer_page(pdf, fig3)
        image_page(pdf, COPY / "paper_exact" / "figures" / "figure3_reproduced.png",
                   "高口論文 Fig.3 の再現結果",
                   "左：C≈0、右：C≈0.5。高Cではobserver曲線の抑制が特に大きい。"
                   "表示点は10ネットワーク×各1000初期seedの平均。", 5)
        clustering_page(pdf, cdata)
        image_page(pdf, COPY / "requested_variant" / "figures" / "c_vs_giant_component.png",
                   "ER由来ネットワーク：Cと巨大連結成分",
                   "横軸は目標Cではなく実測C。青は元ネットワークLCC、橙はφ=0.1のobserverを"
                   "ランダム配置した後の残存LCC U（1000配置平均）。", 7)
        interpretation_page(pdf)
        final_page(pdf)
    print(OUT)


if __name__ == "__main__":
    main()
