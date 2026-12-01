# Pも隔離するobserverによるSIR/SPIR比較

2026-10-26のユーザー指定に基づく実験。以前の「未感染Sだけを免疫化するobserver」とは区別する。

## 規則

- 隣人がIになった瞬間、observerが検知する。SPIRのPは感染性を持つが検知できない。
- observerは自身と、検知されたI以外の全隣人を隔離・防御する。Pも隔離する。
- Sの隔離は以後の感染を防ぐ。既感染P/Iの隔離は以後の伝播を止めるが、P→I→Rの進行は維持する。
- 既感染P/Iは隔離されてもR∞に含める。検知されたIを、その検知によって隔離することはない。
- observerがSなら検知時に自身を防御する。P/Iなら自身も隔離する。
- 元のgraphを監視の隣接関係として維持する。隔離後のP→Iも検知可能で、observerの監視機能は継続する。

初期感染者を非observerにそろえると、SIRではobserverは感染しない。SPIRでは検知不能のPからobserver自身が感染することがある。

## 計算条件

- N=10000、各点1000回の流行平均（早期終息も含む）。初期感染者は非observer1人で、SIRはI、SPIRはPから開始。
- ER・RR・BA、平均次数約4。各種類1graphを固定し、各phiでobserver配置も固定する。
- phi=0.05,0.10,0.30。
- P=0..0.90、0.01刻みの91実測点。Pは1辺あたり感染確率で、observer割合phiとは異なる。
- SIRはmu=1、lambda=P/(1-P)。
- SPIRは以下の4組を比較。以前の率配分実験と同じく、(mu1+mu2)/2=1を固定する。平均滞在時間の固定ではない。

| mu1（P→I） | mu2（I→R） |
|---:|---:|
| 0.25 | 1.75 |
| 0.50 | 1.50 |
| 1.00 | 1.00 |
| 1.50 | 0.50 |

SPIRもP期・I期で同じlambdaを使い、

`P = 1 - [mu1/(lambda+mu1)] [mu2/(lambda+mu2)]`

を満たすようにlambdaを逆算する。

`lambda = {-(mu1+mu2)+sqrt[(mu1-mu2)^2+4*mu1*mu2/(1-P)]}/2`

これは介入前の1辺感染力をそろえる条件。隔離を受けた後の実効感染確率は介入の結果である。

## 実装と検証

- API: `SpirSimulator.simulateReactiveObservers`。既存APIは従来の実験用に維持。
- 実験入口: `ReactiveObserverComparisonMain`。
- 設定: [reactive-observer-n10000.properties](../../config/reactive-observer-n10000.properties)。masterSeed=20261023。
- `ReactiveObserverTest`で4nodeの全状態を列挙した独立な連続時間Markov連鎖と照合。
- SIRのobserver非感染、P期のobserver感染、隔離後の感染経験者の算入、再利用時の隔離初期化も検証。
- 本計算前の全JUnitテスト50件と小規模実行は成功。

## 結果と再実行

出力先: [out/reactive_observer_sir_spir_n10000](../../out/reactive_observer_sir_spir_n10000/README.md)。4,095条件、計4,095,000回。

- `results.csv`: 集計値、率、graph/observer seed、隔離条件、初期人数・候補を明記。
- `verification.json`: 全条件の網羅、換算式、感染・隔離人数の検証。
- `figures/sir_spir_all_mu1.png`: 全4組を重ねた3(phi)×3(network)比較。
- `figures/sir_spir_mu1_*.png`: 各組とSIRの比較。
- `figures/sir_spir_comparison.pdf`: 一覧と4組それぞれをまとめた5ページ。
- `figures/observer_infection_fraction.png`: observer内の感染経験者割合。
- `source_snapshot/`: 実行時コードとchecksum。

帯は固定graph・observer配置に条件付けた試行間の正規近似95%信頼区間。network間変動を含むCIではない。

```bash
./gradlew :app:runReactiveObserverComparison --args="--config=config/reactive-observer-n10000.properties --outputDir=out/reactive_observer_sir_spir_n10000_rerun"
.venv/bin/python notebooks/verify_reactive_observer_comparison.py --input=out/reactive_observer_sir_spir_n10000_rerun/results.csv
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/plot_reactive_observer_comparison.py --input=out/reactive_observer_sir_spir_n10000_rerun/results.csv
```

既存CSVの上書き防止のため、再実行時は新しい出力先を指定する。
