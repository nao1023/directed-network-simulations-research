# SIRにおけるobserver感染可能性の比較検証

## 結論と論文の規則

以前の感染可能条件は「感染感受性だけがあるが検知時に自身を即時防御するobserver」ではなく、「検知しても自身を防御しないobserver」だった。さらに初期感染者をobserverからも選んでいた。この条件は論文のobserverとは異なる。

Takaguchi et al. (2014), IntroductionおよびFig. 1では、observerは隣人の感染を即座に検知し、その感染者を除く他の隣人を免疫化する。observer自身は感染せず、検知された感染者はIのまま残る。Fig. 1でも感染者は黒、免疫化された隣人は青として別に示される。感染者本人を即時隔離する規則ではない。

本文: https://arxiv.org/html/1312.6468

出版情報: https://doi.org/10.1103/PhysRevE.90.012807

論文のobserverを、あらかじめ感染不可にする代わりに「感受性はあるが、隣人がIになった瞬間に自分を防御する」と実装しても、SIRでは同じ感染過程になる。ただし初期感染者を両条件で非observerにそろえる必要がある。これは論文の規則からの推論であり、論文自体が感染可能observerの比較を行っているわけではない。

## 一致する理由

非observerから開始するSIRでは、observerへ伝播が起こる前に、その伝播元がIになった瞬間にobserverが検知・自己防御できる。検知に遅延がなく、初期感染者がobserverでなければ、最初のobserver感染が起こる機会がない。非observerの免疫化も同じ時点で行うため、その後の感染可能辺と感染・回復率が一致する。この議論をイベントごとに繰り返せる。

自己防御は検知された感染者を隔離することとは異なる。observer近傍の外側へ向かう感染者の辺は、論文の規則では残る。

## 実装で差が生じていた箇所

`SpirSimulator.isInfectableSusceptible`は感染可能条件でobserverを感染対象に含める。一方、従来の`activateAdjacentObservers`はobserverの隣人だけを免疫化するため、observer自身へのSI辺が残っていた。感染したobserverも`finalRecoveredCount / N`に算入される。

また`chooseInitialSeeds`は従来の感染可能条件ではobserverも候補に含める。初期observer感染には、隣人の感染を事前に検知して自己防御する機会がない。初期状態の違いなので、感染過程の比較から独立して扱う必要がある。

以前の2条件は乱数seedも別々だった。そのため、上記の系統的な差に加えてMonte Carlo誤差も含まれていた。乱数の違いだけでは、高Pに見られた系統的な差は説明できない。

## 解析できる3ノード例

`0 — 1(observer) — 2`の経路を考え、初期感染者を0または2から選ぶ。

- 論文型の感染不可observer: 反対側の非observerが免疫化され、最終感染者数は必ず1。
- 自己防御なし・感染可能observer: 反対側は免疫化されるが、observer自身が確率Pで感染し、最終感染者数の期待値は`1 + P`。
- 即時自己防御あり・感染可能observer: observer自身も防御されるので、最終感染者数は必ず1。

P=0.5なら、期待最終感染者数はそれぞれ1, 1.5, 1。感染可能条件の初期感染者を全ノードから選ぶ従来条件では、期待値は`1 + (2/3)P + (1/3)2P/(1+P)`となり、P=0.5では約1.55556。

自己防御を追加してもobserverを初期感染者に許すと、期待値は`1 + (1/3)2P/(1+P)`となり、P=0.5では約1.22222。したがって、自己防御と初期感染者の条件を両方そろえる必要がある。

別の例`observer — I — S`では、右端Sはobserverの隣人ではない。論文型の規則ではIから右端Sへの感染が可能である。Iを即時隔離する実装へ変更すると、この経路も遮断されるため別モデルになる。

## 検証と再計算

`SirObserverEquivalenceTest`で以下を検証する。

1. 自己防御なしのobserverが検知後に感染する小規模反例。
2. 即時自己防御ではobserverが感染せず、検知された感染者は通常の回復まで残ること。
3. observer初期感染が自己防御だけでは防げないこと。
4. 検知された感染者がobserver近傍の外へ伝播できること。
5. 3ノード例の期待値と各20,000試行の実測平均の一致。
6. ER、N=200、4通りのobserver割合、6通りの感染率、100seedの計2,400組で、感染不可条件と即時自己防御条件の初期感染者、最終感染者数、流行時間、ピーク感染者数、全非observerの最終状態が試行ごとに完全一致すること。

大規模比較はN=10000、各点1000回、ER/RR/BA、平均次数約4、phi=0.10、mu=1、P=0..0.99 (0.01刻み)、lambda=mu*P/(1-P)。ネットワークごとに固定graphと固定observer配置を用い、4条件を同じ乱数seedで比較する。

- `SIR_OBSERVER_PROTECTED`: 感染不可、非observer seed。
- `SIR_OBSERVER_INFECTABLE`: 感染感受性あり・検知時即時自己防御、非observer seed。
- `LEGACY_INFECTABLE`: 自己防御なし、observer seedも許す。
- `INFECTABLE_COMMON_SEEDS`: 自己防御なし、非observer seed。

observer自身の免疫化人数は即時自己防御条件にだけ加算されるため、`meanImmunizedFraction`は感染不可条件と一致する指標ではない。比較対象のR_infは感染経験者数/Nであり、免疫化された人数は含めない。

既存のSIR/SPIR用`simulate` overloadの動作は維持し、SIR検証用の`simulateSirObserverVariant`に自己防御とseed候補の指定を追加した。今回のSIR比較runnerは修正後の2条件を標準とし、`--audit=true`で原因切り分け用2条件も計算する。SPIRに対して今回の一致を主張するものではない。

```bash
./gradlew test
./gradlew :app:runSirObserverComparison --args="--n=10000 --runs=1000 --phi=0.10 --pStep=0.01 --pMax=0.99 --audit=true --output=out/sir_observer_p_corrected/results.csv"
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/plot_sir_observer_comparison.py
```

元の結果は`out/sir_observer_p_comparison/`に残し、修正後の結果を`out/sir_observer_p_corrected/`に出力する。P=1はmu=1の下で無限大lambdaになるため除く。各点の平均は早期終息試行も含む。帯は固定graph・配置に条件付けた試行間の正規近似95%信頼区間であり、graph間の変動は評価していない。

## N=10000での実測結果

4条件 × 3ネットワーク × 100点 × 1000回、計1,200,000試行を実行した。感染不可条件と即時自己防御条件は全300点で平均R_inf、R_infの標準偏差、平均流行時間、平均発動observer割合がCSVの記録精度で完全一致した。最大絶対差はいずれも0。

P=0.90における比較:

| Network | 感染不可 | 感受性あり・即時自己防御 | 自己防御なし・同じ非observer seed | 従来の全node seed |
|---|---:|---:|---:|---:|
| ER | 0.562322 | 0.562322 | 0.614184 | 0.608121 |
| RR | 0.655692 | 0.655692 | 0.715113 | 0.706272 |
| BA | 0.553400 | 0.553400 | 0.600967 | 0.594442 |

初期感染者を非observerにそろえても自己防御を外すと差が再現するため、ずれの主因はobserver自身を防御しなかったことと確認できる。初期感染者の候補変更による差の方向は一般には一定でなく、Monte Carlo変動もあるため、上表のseed変更による差を普遍的な増減とは解釈しない。

集計CSVは`out/sir_observer_p_corrected/results.csv`、差分表は`audit_comparison.csv`、自動検証結果は`verification.json`。検証は`python notebooks/verify_sir_observer_equivalence.py`で再実行できる。修正図の赤破線と青実線は同じデータを描画しており、重なることが検証結果そのものである。
