#!/usr/bin/env python3
"""通常SIRの数値計算・結果図・解釈を一つの日本語PDFにまとめる。"""
from pathlib import Path
import argparse
import textwrap
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.image import imread

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--input", type=Path, default=ROOT/"copy/ordinary_sir_network_validation_n100000/results.csv")
parser.add_argument("--output", type=Path, default=ROOT/"copy/ordinary_sir_network_validation_n100000/ordinary_sir_full_report_ja.pdf")
args = parser.parse_args()
d = pd.read_csv(args.input)
N = int(d.N.iloc[0]); runs = int(d.runs.iloc[0]); mu = float(d.mu.iloc[0])
font_path = "/System/Library/Fonts/AppleSDGothicNeo.ttc"
font = FontProperties(fname=font_path)
bold = FontProperties(fname=font_path, weight="bold")

def wrap(s, width=54):
    return "\n".join(textwrap.fill(x, width=width, break_long_words=False,
                     replace_whitespace=False) if x else "" for x in s.split("\n"))
def page(title, subtitle=""):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.07, .95, title, fontproperties=bold, fontsize=18)
    if subtitle: fig.text(.07, .915, subtitle, fontproperties=font, fontsize=10, color="#555")
    return fig
def para(fig, y, text, size=10.3, width=46):
    fig.text(.075, y, wrap(text, width), fontproperties=font, fontsize=size,
             va="top", linespacing=1.5)
def add_table(fig, rows, cols, bbox, size=8.5, scale=(1, 1.45)):
    ax = fig.add_axes(bbox); ax.axis("off")
    table = ax.table(cellText=rows, colLabels=cols, loc="center", cellLoc="center")
    table.auto_set_font_size(False); table.set_fontsize(size); table.scale(*scale)
    for (r,c), cell in table.get_celld().items():
        cell.get_text().set_fontproperties(bold if r == 0 else font)
        if r == 0: cell.set_facecolor("#dbeafe")
        elif r % 2 == 0: cell.set_facecolor("#f5f7fa")
    return table

args.output.parent.mkdir(parents=True, exist_ok=True)
with PdfPages(args.output) as pdf:
    fig = page("ER・RR・BAネットワークの通常SIR検証", "数値計算、理論転移点、シミュレーション結果の総合報告")
    para(fig, .85, f"研究目的\n現在使用しているER、ランダム正則（RR）、BAネットワーク生成器が正しく動作しているかを、observerなしの通常SIRで検証した。N={N:,}、各ネットワークは一度だけ生成し、同じネットワーク上でλを変化させた。各λを{runs:,}回シミュレーションした。")
    para(fig, .68, "感染過程\n各SI辺について感染率λ、各感染者について回復率μ=1とした。次イベントはGillespie法で選択し、初期感染者はランダムに1人とした。感染終了時のRecovered人数をNで割ったものをR∞とした。")
    fig.text(.12, .51, r"$S+I\rightarrow I+I$  （辺ごとの率 $\lambda$）", fontsize=18)
    fig.text(.12, .43, r"$I\rightarrow R$  （感染者ごとの率 $\mu$）", fontsize=18)
    fig.text(.12, .33, r"$T=\frac{\lambda}{\lambda+\mu}$", fontsize=18)
    para(fig, .23, "Tは、1本の感染辺で回復より先に感染を起こす確率である。ネットワーク上のSIRの流行転移は、Tとネットワークの分岐係数の積で評価できる。", size=10)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("理論的な転移点の数値計算", "次数モーメントからλcを計算")
    fig.text(.10, .82, r"$\kappa=\frac{\langle k^2\rangle-\langle k\rangle}{\langle k\rangle}$", fontsize=20)
    fig.text(.10, .73, r"$T_c=\frac{1}{\kappa}$", fontsize=20)
    fig.text(.10, .64, r"$\lambda_c=\frac{\mu T_c}{1-T_c}$", fontsize=20)
    rows=[]
    for network in ["ER", "RR", "BA"]:
        q=d[d.network==network].iloc[0]
        rows.append([network, f"{q.meanDegree:.6f}", f"{q.secondMoment:.6f}",
                     f"{q.kappa:.6f}", f"{q.theoryTc:.6f}", f"{q.theoryLambdaC:.6f}", str(int(q.edges))])
    add_table(fig, rows, ["network","<k>","<k²>","κ","Tc","λc","辺数"], [.07,.43,.86,.22], size=8.5)
    para(fig, .39, "ERの計算\n指定平均次数は4だが、G(N,p)は乱数グラフなので実測平均次数は4.011760となった。実測次数モーメントを使うとκ=4.005449、Tc=0.249660、μ=1よりλc=0.332729となる。理想的なPoisson次数分布ならλc=1/(4−1)=0.333333である。", size=9.7)
    para(fig, .25, "RRの計算\n全ノードの次数が4なのでκ=4−1=3、Tc=1/3、λc=(1/3)/(2/3)=0.5となる。この値はRRでは理論的に明確である。BAでは実測<k²>を用いたλc=0.060213を基準値としたが、次数相関のため近似値である。", size=9.7)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("シミュレーション結果", "実線：平均R∞、破線：理論λc")
    image_path = args.input.parent / "ordinary_sir_validation.png"
    if image_path.exists():
        img_ax = fig.add_axes([.06,.34,.88,.51]); img_ax.imshow(imread(image_path)); img_ax.axis("off")
    para(fig, .28, "図の読み方\nERではλ≈0.33付近、RRではλ=0.5付近から平均R∞と大流行確率が増加する。BAはハブを持つためER・RRより小さいλから感染が広がり始める。ただしBAでは次数相関、有限N、初期感染者が1人であることの影響が大きく、モーメント式のλc=0.060213は厳密な観測転移点ではなく近似的な基準である。", size=9.7)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("転移点付近の実測値と結論", "理論値とシミュレーションの対応")
    rows=[]
    for network in ["ER", "RR", "BA"]:
        q=d[d.network==network].copy(); tc=float(q.theoryLambdaC.iloc[0])
        q["distance"]=(q["lambda"]-tc).abs(); q=q.sort_values("distance").iloc[0]
        rows.append([network, f"{tc:.6f}", f"{q['lambda']:.2f}", f"{q['meanRinf']:.6f}", f"{q['outbreakProbability']:.3f}"])
    add_table(fig, rows, ["network","理論λc","最寄りλ","平均R∞","大流行確率"], [.10,.45,.85,.20], size=9)
    para(fig, .41, "数値結果\nERではλ=0.34で平均R∞=0.001382、λ=0.36で0.007083へ増加した。RRではλ=0.50で0.000869、λ=0.52で0.006628へ増加した。したがってERとRRの立ち上がりは、それぞれの理論転移点の近傍に現れている。BAではλcの近傍で大流行確率がまだ小さいが、λ=0.20で平均R∞=0.007806、λ=0.40で0.124500となり、ER/RRより早く増加する傾向は確認できる。", size=9.5, width=43)
    para(fig, .25, "検証結論\nERは平均次数が指定値の近くにあり、RRは全ノード次数4・辺数200000を満たし、BAはm=2から辺数199997・平均次数3.999940となった。各グラフのself-loopと重複辺は生成後に検査した。通常SIRの結果も、ER・RRの理論転移点と整合し、BAのハブによる低い見かけの転移を再現している。", size=9.5, width=43)
    para(fig, .12, "注意\n有限サイズの確率シミュレーションでは、転移点で完全にゼロから不連続に立ち上がるわけではない。特にBAの厳密な転移点を求めるには、次数モーメント近似に加えて次数相関を含むメッセージパッシングまたは非後退行列のスペクトル半径を用いる必要がある。", size=9.5, width=43)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

print(args.output)
