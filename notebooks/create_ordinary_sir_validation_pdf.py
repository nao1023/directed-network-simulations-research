#!/usr/bin/env python3
"""通常SIRネットワーク検証の数式・結果・解釈を日本語PDFにまとめる。"""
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
parser.add_argument("--input", type=Path, default=ROOT/"copy/ordinary_sir_network_validation/results.csv")
parser.add_argument("--output", type=Path, default=ROOT/"copy/ordinary_sir_network_validation/ordinary_sir_validation_report_ja.pdf")
args = parser.parse_args()
d = pd.read_csv(args.input)
N = int(d["N"].iloc[0])
runs = int(d["runs"].iloc[0])
font = FontProperties(fname="/System/Library/Fonts/AppleSDGothicNeo.ttc")
bold = FontProperties(fname="/System/Library/Fonts/AppleSDGothicNeo.ttc", weight="bold")

def wrap(s, width=55):
    return "\n".join(textwrap.fill(x, width=width, break_long_words=False, replace_whitespace=False)
                     if x else "" for x in s.split("\n"))
def page(title, subtitle):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.07, .95, title, fontproperties=bold, fontsize=18)
    fig.text(.07, .915, subtitle, fontproperties=font, fontsize=10, color="#555")
    return fig
def para(fig, y, s, size=10.5):
    fig.text(.075, y, wrap(s), fontproperties=font, fontsize=size, va="top", linespacing=1.5)

args.output.parent.mkdir(parents=True, exist_ok=True)
with PdfPages(args.output) as pdf:
    fig = page("通常SIRによるER・RR・BAネットワーク検証", "ネットワーク構造の実測値と理論転移点の照合")
    para(fig, .85, "目的\nER、RR、BAの生成器が正しく実装されているかを、observerを使用しない通常SIR感染シミュレーションで検証した。各ネットワークを一度生成し、その同じネットワーク上で感染率λを変化させた。")
    para(fig, .68, f"確率過程\n感染は各SI辺で率λ、回復は各感染者で率μ=1の連続時間Markov過程である。Gillespie法で次イベントを選び、初期感染者はランダムに1人とした。各条件を{runs:,}回繰り返した。")
    fig.text(.12, .53, r"$S+I\rightarrow I+I,\qquad I\rightarrow R$", fontsize=20)
    fig.text(.12, .45, r"$T=\Pr(\mathrm{transmit\ before\ recovery})=\dfrac{\lambda}{\lambda+\mu}$", fontsize=18)
    fig.text(.12, .36, r"$\kappa=\dfrac{\langle k^2\rangle-\langle k\rangle}{\langle k\rangle},\quad T_c=\dfrac{1}{\kappa}$", fontsize=18)
    fig.text(.12, .28, r"$\lambda_c=\dfrac{\mu T_c}{1-T_c}$", fontsize=18)
    para(fig, .20, "局所木近似では、平均余剰次数κに対してTκ>1となると巨視的流行が可能になる。λcはこの条件を連続時間SIRの感染率λへ変換した値である。", size=10)
    plt.axis("off"); pdf.savefig(fig); print("saved page 1"); plt.close(fig)

    fig = page("実測ネットワーク統計", "生成後に計算した次数モーメントと理論転移点")
    rows=[]
    for network in ["ER", "RR", "BA"]:
        q=d[d.network==network].iloc[0]
        rows.append([network, f"{q.meanDegree:.5f}", f"{q.secondMoment:.5f}", f"{q.kappa:.5f}", f"{q.theoryTc:.5f}", f"{q.theoryLambdaC:.5f}", str(int(q.edges))])
    ax=fig.add_axes([.07,.54,.86,.25]); ax.axis("off")
    table=ax.table(cellText=rows, colLabels=["network","<k>","<k²>","κ","Tc","λc","edges"], loc="center", cellLoc="center")
    table.auto_set_font_size(False); table.set_fontsize(10); table.scale(1,1.6)
    for (r,c),cell in table.get_celld().items():
        cell.get_text().set_fontproperties(bold if r==0 else font)
        if r==0: cell.set_facecolor("#dbeafe")
    para(fig, .46, "ERは平均次数4を指定しても有限サイズの乱数ゆらぎがあるため、実測平均次数は3.9446となった。その実測次数モーメントからλc=0.3375を計算した。RRは全ノード次数4なので、κ=3、Tc=1/3、μ=1からλc=0.5が厳密に得られる。BAはハブによって<k²>が大きくなり、λcがER・RRより低くなる。")
    para(fig, .25, "有限N・有限反復では、理論点で曲線が鋭くゼロから立ち上がるとは限らない。初期感染者1人では、理論転移点以下でも小流行が起こり、R∞=1/Nの基底値がある。そのため平均R∞だけでなく、大流行確率（R∞≥0.01）も併記した。")
    plt.axis("off"); pdf.savefig(fig); print("saved page 2"); plt.close(fig)

    fig = page("シミュレーション結果", "破線は次数モーメントから計算した理論λc")
    ax1=fig.add_axes([.10,.56,.82,.29]); ax2=fig.add_axes([.10,.13,.82,.29])
    colors={"ER":"#1f77b4","RR":"#2ca02c","BA":"#d62728"}
    for network in ["ER","RR","BA"]:
        q=d[d.network==network].sort_values("lambda"); c=colors[network]; tc=q.theoryLambdaC.iloc[0]
        ax1.plot(q["lambda"],q.meanRinf,color=c,lw=1.8,label=f"{network} λc={tc:.3f}")
        ax1.axvline(tc,color=c,ls="--",alpha=.65)
        ax2.plot(q["lambda"],q.outbreakProbability,color=c,lw=1.8,label=network)
        ax2.axvline(tc,color=c,ls="--",alpha=.65)
    ax1.set_ylabel("平均 R∞"); ax1.legend(fontsize=8); ax1.grid(alpha=.25); ax1.set_ylim(bottom=0)
    ax2.set_xlabel("λ（μ=1）"); ax2.set_ylabel("大流行確率"); ax2.legend(); ax2.grid(alpha=.25); ax2.set_ylim(bottom=0)
    para(fig, .07, "ERとRRは理論転移点付近から大流行確率と平均R∞が増加し、BAは次数分散が大きいため低いλから増加する。理論点と数値曲線の完全一致を要求するのではなく、増加領域が理論点の近傍に現れ、ネットワーク構造による順序（BAの低閾値、RRのλc=0.5）が再現されているかを確認する。", size=9.5)
    plt.axis("off"); pdf.savefig(fig); print("saved page 3"); plt.close(fig)

print(args.output)
