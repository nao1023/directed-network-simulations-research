# SIR/SPIR: ER・configuration SF、平均次数4・8

2026-10-29のユーザー指定。出力は `out/comprehensive_sir_spir_20261029/`。実行状態は同フォルダの `RUN_STATUS.json`、完成時の検証は `verification.json` を参照する。

## 共通条件

N=100000、初期感染者100人、各条件100回。初期nodeは非observerから重複なしで一様に選び、全員を同時にSIRのI／SPIRのPへ置く。R∞は初期感染者も含む最終感染経験者数/N。早期終息を除外しない。

P=0..0.95を0.05刻み、さらに0.99を実測する。P=1は有限の率へ逆変換できないため含めない。数値の臨界点・細分化した立ち上がり値は推定しない。

4種類の固定graph（ER4/SF4/ER8/SF8）を全介入条件で共通利用。各Φのobserver配置も固定し、master seed=20261029からgraph/observer/epidemicの乱数を独立に導く。流行seedと全100人の初期nodeをrawに保存する。

## 比率と感染率

SIRはμ=1、λ=P/(1−P)。SPIRはP状態とI状態の両方から感染し、P→I率μ1、I→R率μ2。λ1:λ2=1:1,2:1、μ1:μ2=1:1,2:1,3:1。

μ1+μ2=2で時間単位を定める。λ1=a*x, λ2=xとして

`P=1−[μ1/(μ1+λ1)][μ2/(μ2+λ2)]`

を満たす正のxを安定な二次方程式の根で逆算する。μ比変更は平均感染期間を固定する操作ではない。同じSIR条件は6通りの図に共通利用し、重複計算しない。

## 介入モデル

Φ=0では介入なし。Φ=.1,.3,.5では次の3モデル。健康状態S/P/I/Rと隔離は独立。隔離されたP/IはP→I→Rを続けて最終感染者に含まれるが感染を広げず、隔離されたSはSのまま感染を受けない。

- 新たな隣人がIになった時、およびobserver自身がIになった時に即時発動する。次の確率的感染イベントより先に処理する。
- observer自身は必ず隔離。隣のIによる発動ではその検知のきっかけのIを隣人操作から除外。自身の発症では除外する隣人はない。
- 既に発動したobserverも、新しい隣人I・自己発症で再発動する。隔離・回復後も元graphで監視を継続する。
- モデル1: 対象隣人全員を隔離。
- モデル2: 対象隣人ごと・発動ごとに独立に50%で隔離。
- モデル3: 隣人を隔離せず忠告。忠告のたび受け手の感染率を1/2倍し、1/2,1/4,1/8,…と累積させる。感染源としての率を変える操作とは区別する。

## Configuration SF

指数3を目標に、最小次数2（平均4）／4（平均8）、上限floor(sqrt(N))=316の連続Paretoを確率丸めして次数を作る。次数総和が正確にN×指定平均になるまで、許容範囲内のnodeを一様選択して±1調整する。調整回数を記録する。厳密な離散p(k)∝k^-3を主張しない。

stubを無作為に結合し、自己ループ・多重辺を次数保存swapで修復した後、20E回の中立なedge swapを試行する。次数列を保存した単純configurationモデルの近似であり、有限回の混合で厳密な独立一様標本であるとは保証しない。修復数、試行数、受理数、次数相関も記録する。

ネットワーク監査では平均次数、次数二乗平均、最大・最小次数、最大連結成分、成分数、孤立node数、次数相関、10000点のクラスタ係数標本を保存。別実装のBFS、次数総和、自己ループ・多重辺、保存graphのSHA256を本計算前に照合する。

実測平均次数はER4=4.00076、SF4=4、ER8=8.02024、SF8=8。ERの指定値からの有限Nの揺らぎは実測のまま示す。最大成分割合はER4=.97991、SF4=1、ER8=.99964、SF8=1。

## 検証と出力

新しい過程は、active感染可能arcをmax(λ1,λ2)で提案し、発信元stage率と受け手の忠告係数で受理するexact rejection thinning。拒否イベントでも時間を進める。無向隣接リストを使う独立4node CTMCでは感染候補を全走査し、50%隔離の全結果を分岐して厳密平均を計算する。

全68 JUnitテストが成功。全モデル・比率・graphを含む840条件×3回の試走を生データから検証し、本結果と分離する。本計算は5880条件×100回=588000試行。うちobserverなし588条件を先行実行し、observerあり5292条件を続ける。

生データ検証では全条件の網羅、回数、Pの逆算、初期100人、感染者数=100+伝播回数、SIR observer感染0、P=0で100人、初期nodeの属する連結成分の和による上限、平均・SD・95%区間、source/graph hashを照合する。observer割合の分母は全observerであり、Φ=0では未定義。

- `SIR_SPIR_ER_SF_comprehensive_ja.pdf`: 各図の前に説明を置いた総合PDF。
- `page_index.csv`, `figures/`: ページ案内と図の画像。
- `results.csv`: 全実測値。`suppression.csv`: observerなしからの減少量。
- `points_r100/`: 各条件100試行、乱数seed、全初期node、最終感染者数、ピーク、検知・忠告・隔離の回数。
- `predictions.json`, `CODE_AUDIT.md`, `prediction_checks.csv`: 計算前の予想・精査と事後照合。
- `network_audit.csv`, `degree_distribution.csv`, `networks/`, `network_sha256.json`: graphの来歴と性質。
- `source_snapshot/`, `test_verification.json`, `smoke_verification.json`, `verification.json`: 再現・検証記録。

95%区間は固定graphと固定observer配置での試行間の正規近似区間であり、graph間の変動を含まない。補助図は感染規模の減少量、observer感染割合、observerなしでの流行ピーク。図は6比率を2行×3列で比較する。

追加検証では保存seedから全observer配置を再構成し、全初期nodeのobserver除外、感染したobserver数と自己発症処理数の一致、モデル3での隔離人数と発動observer人数の一致を確認する。独立な2nodeの指数時計競争の検証50000回では、感染したobserverが感染源より先にIとなる割合は.496134716（理論.5）だった。この検証試行は本計算の100回平均には含めない。PDF末尾に実測の代表値とこの解釈を追加する。

## 再開と作図

```bash
./gradlew :app:runComprehensiveComparison --args="--out=out/comprehensive_sir_spir_20261029 --plan=out/comprehensive_sir_spir_20261029/plan_baseline.csv --runs=100 --initial=100 --parallelism=8"
./gradlew :app:runComprehensiveComparison --args="--out=out/comprehensive_sir_spir_20261029 --plan=out/comprehensive_sir_spir_20261029/plan_observers.csv --runs=100 --initial=100 --parallelism=8"
.venv/bin/python notebooks/verify_comparison_interventions.py
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/comprehensive_sir_spir_study.py report
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/add_comparison_findings.py
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/add_comparison_zoom.py
```

完了した条件のrawを再利用して再開する。ネットワーク生成とprepareは再実行しない。元の研究PDF・コードはそのまま保存する。

## 完了結果

全5880条件・588000試行が完了し、生データ・初期node・率の換算・平均と区間・介入規則・source/graphの整合を検証した。PDFは89ページ。主図は全条件を2行×3列で掲載し、各図より前に説明を置く。P≤.5の共通範囲で全7曲線の95%上端が.20以下となる条件には、追加の拡大図19ページを掲載する。全範囲P≤.99の主図は残している。11章のPDFしおりと、全89ページの `page_index.csv` で参照できる。

observerなしの全比率とSIRの平均R∞の最大差は約.00203（約.203 percentage points）。代表P=.5,.95でのモデル1/2の点推定の方向は168/168比較で事前予想と一致した。SPIRがSIRより小さい条件もそのまま保持している。これらを全条件での有意差や数学的な大小順序とは解釈しない。小規模自己発症の検証は別試行であり、本計算の平均には混ぜていない。

最終PDFのSHA256、raw全ファイルのchecksum、observer配置のchecksumも保存した。しおり追加用のPostScriptは `report_bookmarks.ps`。
