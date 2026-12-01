# SPIRのP≈.9以降の傾き増大（2026-11-04）

成果物：[理論・simulation PDF（24ページ）](../../out/highP_spir_20261104/SPIR_highP_acceleration_theory_and_simulation_ja.pdf)。完了・hashは`out/highP_spir_20261104/COMPLETED.json`。証明全文は[finite_graph_proof.md](../../out/highP_spir_20261104/finite_graph_proof.md)。

ユーザーは「直近のsimulationでP=.9付近からSPIRが急増する理由を、検証simulationと論理式でまとめたPDF」を依頼。対象ページを確認しつつ、引き金I包含・ER4・phi=.3・全隔離・lambda/mu比1:1を主対象に、SF4・phi=.5・無介入・P可視対照・他率比も確認した。

## 示した式

有限graph/observer配置を固定し、非observer M人からK>=1人を一様非復元抽出してPで同時初期化。observer–非observer辺が存在し、Pは未検知、隣人I検知時にobserver自身が確実に隔離される。mu1,mu2>0、lambda1=a*x、lambda2=x、a>0。

Fmaxは初期感染者を含む元成分の合計割合の期待値。この条件で

`Fmax - E[Rinf] = C/x + O(x^-2), C>0`。

最初の発症より前に全成分を感染させる確率から上界O(1/x)、未感染observerを守る初期発症イベントから正の下界Omega(1/x)を示す。有限CTMCの終端期待値がxの有理関数であることを合わせ、最初の非零項を確定する。

無介入の1辺確率`P=1-mu1*mu2/[(a*x+mu1)(x+mu2)]`に変換すると

`F(P)=Fmax-A*sqrt(1-P)+O(1-P), A>0`、`F'(P)~A/[2sqrt(1-P)]`。

N固定でP→1の漸近であり、P=.9の普遍的な特異点や、N→∞の転移点を証明したものではない。全隔離だけでなく、observer自身の隔離が確実な50%隣人隔離・累積忠告にも同じ評価が適用できる。旧引き金I除外にもこの高P命題は適用可能。P可視対照/observerなしは前提を外れる。

3node（A–B,A–O、Oのみobserver、初期A/B一様）の独立解では、全0<P<1の凸性を厳密に示し、`F=1-(7/12)sqrt(1-P)-(1/8)(1-P)+O((1-P)^(3/2))`を得た。平均次数4のgraphそのものの例ではない。

## 新規計算の証拠

主計算はN8000 ER4/SF4各3保存graph、初期8人（ER4 phi=.3は初期1人も）、各150回で151200試行。元N100000 ER4・初期100人の追加8100試行。主計算完了後に別の予想を保存してP=.9999/.99999へ追跡12000試行。計171300試行。別枠の独立3node CTMC照合120万試行・pilot600試行を合算しない。

graph/observerは明示的に再利用、新しい流行master seed=2026110411。kernel不変、P可視化だけ独立対照コピー。小系→pilot→主計算→追跡の各段階を全raw検証して進めた。既存大規模workerを変更していない。

ER4 phi=.3・10万node・率比1:1の区間平均傾きは、[.8,.9]で1.364、[.9,.99]で3.793、[.99,.999]で17.894。N8000の3graphでも傾き差は全て正で、graph間t近似区間も0を含まなかった。固定graph内CIとgraph間CIを区別する。

P可視化では病期・率を維持しても感染が大幅に抑えられた。observerなしの同じP変換では飽和し、傾きは増えない。変換だけで十分という説明にはしない。主対象の高Pでは観測した100回全てが5%以上の流行で、平均増加は主に大流行時の規模増加として現れた。

10万node phi=.3の欠損の有限区間指数は、[.999,.9999]で.500723、[.9999,.99999]で.499284。点推定であり、理論値.5を強制したfitではない。

## 再開時

`out/highP_spir_20261104/README.md`、`predictions.json`、`endpoint_followup_predictions.json`、`*_VERIFIED.json`、`analysis_verification.json`、`network_provenance.json`を読む。rawの病期別感染数と隔離状態別countsは新たに記録したが、感染observerの条件付き3分類は本件の対象にしていない。Gradle test成功、既存タスクはUP-TO-DATE。
