# Takaguchi observer-node epidemic model

Takaguchi, Hasegawa, Yoshida (2014), “Suppressing epidemics on networks by exploiting observer nodes”, *Physical Review E* **90**, 012807 のobserver modelを、ER・BA・高クラスタリングregular network上で比較する研究用Java実装です。外部ランタイムライブラリは使わず、Java標準ライブラリだけでシミュレーションします。

## 数理モデル

無向単純グラフ上で、non-observer nodeの疫学状態を `SUSCEPTIBLE`, `INFECTED`, `RECOVERED`, `IMMUNIZED` とします。observer属性は疫学状態とは別のbooleanであり、observer自身は感染しません。

感染は各SI辺について独立に

```text
S + I -> I + I    rate λ per SI edge
```

回復は各感染者について独立に

```text
I -> R            rate μ per infected node
```

です。現在のSI辺数を `M_SI`、感染者数を `N_I` とすると、Gillespie法のpropensityは

```text
a_inf = λ M_SI
a_rec = μ N_I
a0    = a_inf + a_rec
Δt    = -ln(U) / a0,  U ~ Uniform(0,1)
```

です。感染が選ばれた場合は現在の全SI辺から一様に1本、回復が選ばれた場合は全感染者から一様に1人を選択します。「感染者を選んでから隣人を選ぶ」近似は使っていません。

### Observer intervention

non-observer node `j` の新規感染直後、次の確率イベントより前に処理します。

```text
new infection of j
  -> every observer o adjacent to j detects it immediately
  -> each susceptible, non-observer neighbor x of o, except j,
     becomes IMMUNIZED
```

`j` 自身、すでに `INFECTED`、`RECOVERED`、`IMMUNIZED` のnodeを変更しません。複数observerも全て処理します。初期感染者についても時刻0で同じ規則を発動します。免疫化で消滅したSI辺は同じ処理内でSI辺集合から除去されるため、次イベントのrateに即時反映されます。

主要指標は

```text
R_inf = finalRecoveredCount / N
```

です。observerとIMMUNIZED nodeは感染規模に含めません。`infectionEvents` は初期seedを除く `S -> I` 伝播イベント数です。`immunizedCount` はobserver自身を除き、発動したobserverにより `S -> IMMUNIZED` となった人数です。

## ネットワーク

- **ER**: `G(N,p)` を全unordered pairへの独立Bernoulli試行で生成し、`p=<k>/(N-1)` とします。
- **BA**: `m+1` nodeのcliqueから開始し、degree urnにより既存nodeを厳密な次数比例確率で選びます。同じ新規nodeから同一targetを二重選択しません。
- **CLUSTERED**: configuration modelをsimple graphになるまで再生成して次数 `k` のrandom regular graphを作り、2辺swapのうち三角形数、したがってglobal mean local clustering coefficientを増やすものだけを採択します。全nodeのdegreeが `k` のままか最後に検証します。

クラスタリング係数は論文と同じ、局所係数

```text
C_i = 2 T_i / [k_i(k_i-1)]
```

の全node平均です。targetに `maxAttempts` 以内で達しない場合は警告を出し、実測値をCSVに記録します。

## 必要環境とテスト

- Java 21
- 同梱Gradle Wrapper

```bash
./gradlew :app:test --tests 'observermodel.*'
```

observer規則の4-node手計算例を表示できます。

```bash
./gradlew :app:runObserverDebug
```

## 実行

まず小規模サンプル設定で確認します。

```bash
bash scripts/run-observer-small.sh
```

または直接指定します。

```bash
./gradlew :app:runObserverExperiment \
  --args="--config=config/observer-small.properties"
```

引数は設定ファイルより優先されます。

```bash
./gradlew :app:runObserverExperiment \
  --args="--config=config/observer-small.properties --runs=100 --targetC=0.5"
```

設定なしのデフォルトは `N=10000`, ER `<k>=4`, BA `m=2`, regular `k=4`, target `C=0.5`, `networkInstances=10`, `runs=1000`, `φ=0.00...0.30 (step 0.01)`, `λ=μ=1` です。大きな計算なので、先に `--quick` または小規模設定を使用してください。

主なパラメータ：

| 名前 | 意味 |
|---|---|
| `n` | node数 |
| `meanDegree` | ERの指定平均次数 |
| `baM` | BAの新規nodeあたり辺数 |
| `regularDegree` | clustered networkの次数 |
| `targetC` | clustered networkの目標係数 |
| `maxAttempts` | edge swap試行上限 |
| `lambda`, `mu` | 感染・回復rate |
| `phiStart`, `phiEnd`, `phiStep` | observer割合の範囲 |
| `networkInstances` | 各network typeの独立network数 |
| `runs` | 各 `(network instance, φ)` の流行run数 |
| `masterSeed` | 全乱数の基準seed |
| `observerPlacement` | `fixed` または `per-run` |
| `networks` | 例 `ER,BA,CLUSTERED` |
| `outputDir` | CSV出力先 |

研究図を滑らかに見せる場合は、線を補間するのではなく `phiStep` を小さくして実測点を増やします。例えば `phiStart=0.00`, `phiEnd=0.30`, `phiStep=0.01` なら31点をシミュレーションします。

## Observer配置と乱数

`N_observer=round(φN)` nodeを重複なしに一様抽出します。デフォルトの `fixed` は各 `(network instance, φ)` について配置を一度作り、複数の初期seed・感染過程を比較します。`per-run` は各流行runで配置も再抽出します。

`masterSeed` から、domain-separated mixingで次のseedを個別に派生します。

- network generation
- observer placement
- initial seed selectionとepidemic dynamics

派生seedはループの実行順ではなく `(networkType, networkInstance, phiIndex, run)` から決まります。同じJava実装、設定、master seedでは同じCSVを再現します。`Math.random()` は使用していません。

## CSV

`raw_results.csv` は1 epidemic runにつき1行です。指定された列に加え、監査用の `networkSeed` と `observerSeed` も記録します。`initialSeed` はnode ID、`randomSeed` は初期seed選択とGillespie dynamicsに使った派生seedです。

`summary_results.csv` は `networkType × φ` ごとの集計です。

- `runs`: 全network instanceを合わせたraw run数
- `meanFinalEpidemicFraction`: 平均 `R_inf`
- `sdFinalEpidemicFraction`: 全raw runの標本標準偏差
- `meanPeakInfectedFraction`
- `meanImmunizedFraction`: `immunizedCount/N` の平均
- `meanDuration`
- `ci95Lower...`, `ci95Upper...`: Student-tによる95% CI
- `ciIndependentUnits`: CI計算に用いた独立単位数

複数network instanceがある場合、同じgraph上のrunを独立network標本とは扱わず、network-instance平均をCIの独立単位にします。network instanceが1つだけなら、そのnetworkとobserver配置に条件付けたrun間CIです。

## 図示

既存のPython仮想環境をセットアップ後、summary CSVから比較図を作れます。

```bash
source .venv/bin/activate
python notebooks/plot_observer_results.py \
  examples/observer-model/output/summary_results.csv \
  -o examples/observer-model/output/comparison.png
```

## クラスの責務

- `observermodel.network`: 無向単純Graph、構造指標、ER/BA/regular/clustered生成
- `observermodel.epidemic`: node状態、Gillespie SIR、SI辺集合、結果
- `observermodel.observer`: 配置StrategyとTakaguchi介入Strategy
- `observermodel.experiment`: 設定、seed派生、二重ループ、統計、CSV
- `observermodel.Main`: CLI入口のみ
- `ObserverRuleDebugExample`: 手計算可能なdebug表示

将来、observer placementやintervention interfaceを差し替えることでhigh-degree配置、検出遅延、検出確率、隔離などを追加できます。
