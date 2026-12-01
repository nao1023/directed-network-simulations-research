#!/usr/bin/env python3
"""observer下SIR/SPIRの理論転移点を詳説する日本語PDFを作る。"""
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
output = result_dir/"theoretical_epidemic_threshold_detailed_ja.pdf"
data = pd.read_csv(result_dir/"branching_thresholds.csv")

font_path = "/System/Library/Fonts/Supplemental/Arial Unicode.ttf"
font = FontProperties(fname=font_path)
bold = FontProperties(fname=font_path, weight="bold")

def wrap(text, width=51):
    return "\n".join(textwrap.fill(line, width=width, break_long_words=True,
                                    break_on_hyphens=False, replace_whitespace=False)
                     if line else "" for line in text.split("\n"))

def page(title, subtitle=None):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.07, .95, title, fontproperties=bold, fontsize=18)
    if subtitle:
        fig.text(.07, .91, subtitle, fontproperties=font, fontsize=10, color="#444")
    return fig

def para(fig, y, text, size=10.3, spacing=1.5, width=51):
    fig.text(.075, y, wrap(text, width), fontproperties=font, fontsize=size,
             va="top", linespacing=spacing)

def equation(fig, y, expression, size=17, x=.13):
    fig.text(x, y, expression, fontsize=size, va="center")

def table(fig, rows, columns, bbox, widths=None, size=9):
    ax = fig.add_axes(bbox); ax.axis("off")
    t = ax.table(cellText=rows, colLabels=columns, cellLoc="center", colLoc="center",
                 loc="center", colWidths=widths)
    t.auto_set_font_size(False); t.set_fontsize(size); t.scale(1, 1.45)
    for (r, c), cell in t.get_celld().items():
        cell.get_text().set_fontproperties(bold if r == 0 else font)
        if r == 0: cell.set_facecolor("#dbeafe")
        elif r % 2 == 0: cell.set_facecolor("#f5f7fa")
    return t

with PdfPages(output) as pdf:
    fig = page("observer下SIR・SPIRの理論転移点",
               "分岐過程・次数分布・transmissibilityによる詳細導出")
    para(fig, .84,
         "この資料の目的\n"
         "ネットワーク上の感染が、どのPから巨視的流行を起こし得るかを数理的に導出する。"
         "対象は、ランダム配置されたobserver自身が感染しないTakaguchi型介入と、局所的に"
         "木構造とみなせるER・RR・BAネットワークである。")
    para(fig, .65,
         "中心となる結論\n"
         "平均余剰次数をκ、observer割合をΦ、1辺あたりの最終感染確率をPとすると、"
         "流行初期の平均子孫数は Rbranch=P(1−Φ)κ である。したがって理論転移点は")
    equation(fig, .50, r"$P_c=\dfrac{1}{(1-\Phi)\kappa}$", 24, .25)
    para(fig, .40,
         "となる。今回のSIRとSPIRはPを同じに揃えているため、この局所木近似では理論転移点が"
         "同じになる。ただし、感染時間分布、大流行確率、流行速度、最終感染規模まで同じに"
         "なるという意味ではない。")
    para(fig, .22,
         "前提と限界\n"
         "この式は感染初期、単一初期感染者、ランダムobserver、無相関・局所木近似に基づく。"
         "クラスタリング、短いループ、次数相関、有限サイズ、動的免疫化の再結合効果が強い場合は"
         "補正が必要である。")
    fig.text(.075, .055, "N=100,000の実ネットワーク次数モーメントを使用",
             fontproperties=font, fontsize=8, color="#555")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("1. 転移点とは何を意味するか")
    para(fig, .87,
         "感染が1人から始まったとき、感染系列は初期には枝分かれする木として近似できる。"
         "1人の感染者が平均して1人未満しか次世代感染者を作らなければ、感染系列は確率1で"
         "消滅する。平均して1人を超えると、有限でない感染系列が存在する可能性が生じる。")
    equation(fig, .68, r"$R_{\rm branch}<1:\ \mathrm{subcritical}$", 17, .18)
    equation(fig, .60, r"$R_{\rm branch}=1:\ \mathrm{critical}$", 17, .18)
    equation(fig, .52, r"$R_{\rm branch}>1:\ \mathrm{supercritical}$", 17, .18)
    para(fig, .42,
         "ここでRbranchは集団全体の基本再生産数を厳密に表すものではなく、ネットワーク上で"
         "感染辺をたどった後に生まれる感染子孫数の初期平均である。転移点Pcは巨大感染成分が"
         "出現可能になる境界であり、『平均最終感染割合が目で見て急に大きくなる点』とは異なる。")
    para(fig, .24,
         "有限ネットワークでは転移は丸まり、転移点直上の巨大成分も非常に小さい。そのため、"
         "R∞=0.01を超える点、大流行確率が0.1を超える点、曲線の最大傾斜点は、それぞれ異なる"
         "操作的な立ち上がり点になる。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("2. なぜ平均次数だけでは不十分か")
    para(fig, .87,
         "ランダムにノードを1個選ぶ場合、その次数分布はp(k)である。しかし感染は辺を通って"
         "次のノードへ到達する。次数kのノードはk本の辺を持つため、辺の到達先として選ばれる"
         "確率は通常のp(k)ではなく、kに比例して大きくなる。")
    equation(fig, .71, r"$q_k=\dfrac{k p(k)}{\langle k\rangle}$", 20, .27)
    para(fig, .62,
         "到達したノードのk本の辺のうち1本は侵入に使った辺なので、新しい感染候補はk−1本である。"
         "したがって、辺をたどった後の新規候補辺数の平均は")
    equation(fig, .47,
             r"$\kappa=\sum_k(k-1)q_k"
             r"=\dfrac{\langle k^2\rangle-\langle k\rangle}{\langle k\rangle}$",
             18, .12)
    para(fig, .36,
         "となる。このκを平均余剰次数という。次数分布が均一ならκは平均次数に近いが、BAのように"
         "ハブが存在すると二次モーメント<k²>が大きくなり、κも大きくなる。その結果、BAでは"
         "小さなPでも感染系列が増殖可能になる。")
    para(fig, .18,
         "例：4-regular RRでは全ノードがk=4なのでκ=4−1=3。平均次数4のERではPoisson分布の"
         "性質からκ=<k>=4となる。両者は同じ平均次数でも転移点が異なる。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("3. Pとobserver確率を分岐数へ組み込む")
    para(fig, .87,
         "感染者から候補辺を1本選んだとする。その辺が次世代感染者を作るには、次の2条件を"
         "ともに満たす必要がある。")
    para(fig, .74,
         "条件A：辺を感染が通過する。確率はP。\n"
         "条件B：到達先がobserverではない。ランダム配置なら確率は1−Φ。")
    equation(fig, .59, r"$\Pr(\mathrm{successful\ offspring})=P(1-\Phi)$", 18, .13)
    para(fig, .49,
         "感染者1人が持つ平均候補辺数はκなので、成功する次世代感染数の期待値は")
    equation(fig, .37, r"$R_{\rm branch}=P(1-\Phi)\kappa$", 22, .20)
    para(fig, .27,
         "となる。Rbranch=1をPについて解けば、")
    equation(fig, .17, r"$P_c=1/\{(1-\Phi)\kappa\}$", 22, .22)
    para(fig, .10,
         "を得る。Φが増えると感染可能ノードが減るのでPcは大きくなり、κが大きいネットワークでは"
         "Pcは小さくなる。", size=9.5)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("4. SIRとSPIRでPcが同じになる理由")
    para(fig, .87,
         "SIRでは感染辺上で感染rate λと回復rate μが競合する。回復より先に少なくとも1回感染が"
         "起こる確率は")
    equation(fig, .73, r"$P_{\rm SIR}=\dfrac{\lambda}{\lambda+\mu}$", 20, .24)
    para(fig, .64,
         "SPIRではP期とI期の両方に感染性がある。λ₁=λ₂=λとし、P→I rateをμ₁、I→R rateを"
         "μ₂とすると、両段階で一度も感染しない確率を引くことで")
    equation(fig, .49,
             r"$P_{\rm SPIR}=1-\dfrac{\mu_1}{\lambda+\mu_1}"
             r"\dfrac{\mu_2}{\lambda+\mu_2}$", 19, .12)
    para(fig, .39,
         "を得る。今回の横軸ではλをモデルごとに逆算し、PSIR=PSPIR=Pとしている。感染期が1段階か"
         "2段階かにかかわらず、1本の候補辺が次世代感染を作る周辺確率は同じPである。したがって"
         "平均子孫数P(1−Φ)κと、その境界Pcも同じになる。")
    para(fig, .20,
         "ただし、同一個体から複数辺への感染は共通の感染期間を共有するため相関する。SIRとSPIRで"
         "感染期間分布も異なる。この相関や時間構造は消滅確率、大流行確率、流行速度、最終規模を"
         "変え得るが、一次モーメントによる転移条件には現れない。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("5. observerの即時免疫化をどう扱っているか")
    para(fig, .87,
         "Takaguchiモデルではobserver自身が感染しない。局所木構造で、感染者Aがobserver Oに"
         "隣接している状況を考える。")
    fig.text(.23, .70, "A ── O ── B\n     │\n     C",
             fontproperties=font, fontsize=22, family="monospace")
    para(fig, .55,
         "OがAを検知するとBとCを免疫化する。しかし木構造では、感染はもともとOを通ってB・Cへ"
         "進めない。したがって、この即時免疫化はA側から到達可能な感染枝の一次分岐数をさらに"
         "減らさない。observer自身が感染不能である効果は、既に係数1−Φへ入っている。")
    para(fig, .35,
         "三角形や短いループがあれば、BやCへ別経路から感染が到達できる。この場合は免疫化の"
         "タイミングが重要であり、Pを検知できないSPIRとSIRの差が生じる。したがって"
         "P(1−Φ)κによる式は、局所木ネットワークの一次近似であり、高クラスタリングnetworkへ"
         "そのまま適用してはいけない。")
    para(fig, .16,
         "BAも完全な無相関木ではない。ハブ、有限サイズ、次数相関、ループの影響があるため、"
         "次数モーメント式は近似値として解釈する必要がある。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("6. 実ネットワークの次数モーメントとPc")
    moment_rows=[]
    for network in ["ER","RR","BA"]:
        q=data[data.networkType==network].iloc[0]
        moment_rows.append([network,f"{q.meanDegree:.5f}",f"{q.meanSquaredDegree:.5f}",
                            f"{q.meanExcessDegree:.5f}"])
    table(fig,moment_rows,["Network","<k>","<k²>","κ"],
          [.09,.70,.82,.17],[.20,.25,.25,.25],10)
    pc_rows=[]
    for network in ["ER","RR","BA"]:
        for phi in [.05,.10,.30]:
            q=data[(data.networkType==network)&(data.phi.round(2)==phi)].iloc[0]
            pc_rows.append([network,f"{phi:.2f}",f"{q.criticalP:.4f}"])
    table(fig,pc_rows,["Network","Φ","理論Pc"],
          [.16,.23,.68,.42],[.32,.25,.32],10)
    para(fig,.16,
         "使用した10万ノードnetworkそのものから<k>と<k²>を計算した。ER・RRでは局所木近似が"
         "比較的良い。BAのPcは巨大成分が理論上出現可能になる小さなPを示すが、その巨大成分は"
         "転移点直上では非常に小さいため、平均R∞の図で明瞭に見える立ち上がりはもっと右になる。")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("7. 理論Pcと図の立ち上がりを混同しない")
    para(fig,.87,
         "理論Pc\n"
         "N→∞で巨大感染成分が初めて存在可能になる境界。分岐過程の平均子孫数が1になる点。")
    para(fig,.73,
         "見かけの立ち上がり\n"
         "有限Nの平均R∞曲線が肉眼で0から離れる点。初期感染者が巨大成分に入る確率と、巨大成分"
         "自体の大きさの積を含むため、理論Pcより右に見えることが多い。")
    para(fig,.56,
         "操作的転移点\n"
         "R∞≥0.01、大流行確率≥0.1、susceptibility最大など、研究者が定めた有限サイズ指標。"
         "基準が異なれば数値も異なるので、必ず定義を併記する。")
    para(fig,.39,
         "より厳密に推定する方法\n"
         "複数のNについてPを転移点周辺で細かく走査し、平均有限クラスターサイズ、分散、"
         "susceptibility、大流行確率を測る。各Nで得たピーク位置を有限サイズスケーリングし、"
         "N→∞へ外挿する。BAでは次数カットオフもNとともに変化するため特に重要である。")
    para(fig,.18,
         "教授への短い説明\n"
         "『理論転移点は、辺をたどった感染者の平均余剰次数κに、感染成功確率Pとnon-observer"
         "確率1−Φを掛けたP(1−Φ)κ=1から求めています。SIRとSPIRはPを等しくしているため、"
         "局所木近似ではPcが同じです。図の立ち上がりは有限サイズの操作的指標なので、理論Pcと"
         "完全には一致しません。』",size=9.7)
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

    fig = page("8. 式の適用範囲とセルフチェック")
    para(fig,.87,
         "この導出で仮定したもの\n"
         "・感染初期でSがほぼ枯渇していない。\n"
         "・単一seedからの感染系列を分岐過程で近似できる。\n"
         "・observerはランダム配置で、次数と独立である。\n"
         "・observer自身は感染しない。\n"
         "・networkは局所的に木構造で、短いループの影響を無視できる。\n"
         "・次数間相関を無視し、平均余剰次数κで記述できる。")
    para(fig,.58,
         "式を変更すべき場合\n"
         "高次数observer配置では到達先がnon-observerである確率を単純な1−Φにできない。"
         "クラスタリングnetworkでは多型分岐過程や三角形を含む生成関数が必要になる。observerも"
         "感染可能、検知確率、検知遅延、隔離容量がある場合にも状態型を増やした次世代行列が必要である。")
    para(fig,.37,
         "数値の再現性\n"
         "次数モーメントはシミュレーションと同じmaster seedで生成したN=100,000の各networkから"
         "直接計算した。計算結果はbranching_thresholds.csv、計算コードは"
         "BranchingThresholdMain.javaに保存している。")
    para(fig,.20,
         "最終結論\n"
         "ER・RRでSIRとSPIRの立ち上がりが近いことは、共通Pと局所木分岐理論から説明できる。"
         "差が見えないこと自体が直ちにコードミスを意味するわけではない。時間構造の効果を検出"
         "するには、転移点より上の最終規模、クラスタリングnetwork、または有限サイズ解析を見る。")
    fig.text(.075,.055,"作成日：2026年10月24日",fontproperties=font,fontsize=8,color="#555")
    plt.axis("off"); pdf.savefig(fig); plt.close(fig)

print(output)
