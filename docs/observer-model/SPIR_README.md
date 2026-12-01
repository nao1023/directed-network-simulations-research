# 100万node SIR/SPIR observer実験

## モデル

SIR:

```text
S + I -> I + I    rate lambda per SI edge
I -> R            rate mu per I node
```

SPIR:

```text
S + P -> P + P    rate lambda per SP edge
S + I -> P + I    rate lambda per SI edge
P -> I            rate alpha per P node
I -> R            rate mu per I node
```

`P` は感染性を持つ無症状状態です。observerはPを検知できず、新しくIになったnodeだけを検知します。検知時には、そのobserverのS状態の隣人を即時IMMUNIZEDにします。検知を起こしたI、P、R、IMMUNIZED、observer自身は変更しません。SPIRの初期感染者はnon-observerから一人選びPにします。SIRではIにします。

SIRとSPIRは平均感染期間をそろえて比較します。SIRの回復率を `mu_SIR=1` とし、SPIRでは各 `alpha>1` に対してIからの回復率を

```text
1/alpha + 1/mu_I = 1/mu_SIR = 1
mu_I = alpha/(alpha-1)
```

とします。これは各待ち時間そのものを同一にするという意味ではなく、指数分布に従う合計待ち時間の期待値を同一にするという意味です。基準値 `alpha=2` では、平均P期間0.5、平均I期間0.5です。

Gillespie法では、P/IからSへ向かう全感染可能辺が同じrate `lambda` を持つため、その全辺集合から一様に選びます。onset、recoveryはそれぞれP集合、I集合から一様選択します。

## Network

- ER: 厳密な `G(N,p)`, `p=4/(N-1)`。geometric skippingで疎グラフを生成
- BA: `m=2` のdegree-proportional preferential attachment
- CLUSTERED: ring上で距離1・2を接続したdegree-4 latticeから開始し、degree-preserving edge swapで `C=0.3` まで三角形を減らす。生成後に単純性、全nodeのdegree=4、連結性、Cを検証

CLUSTEREDは次数保存rewiringを用いますが、C=0.5のring latticeからCを下げる方式です。元論文のrandom regular graphからCを増加させる生成手順とは初期条件が異なるため、この違いを解釈時に混同しないでください。

## 本実験設定

[spir-n1000000.properties](../../config/spir-n1000000.properties)に保存しています。

- `N=1,000,000`
- SIR: `mu=1`。基準SPIR: `alpha=2, mu_I=2`。どちらも平均感染期間1
- Fig.1--3: `lambda=1`, `phi=0.00...1.00`, step 0.01
- Fig.4--7: `phi=0.1,0.3`。`lambda=0.00...1.00` はstep 0.02、`1.1...4.0` はstep 0.1
- Fig.8: `lambda=1`, `phi=0.1,0.3`、`alpha=1.1,1.25,1.5,2,3,5,10,20`。各alphaで平均合計感染期間を1に固定
- 各条件1000反復
- 8並列、run番号からseedを派生するため並列順序に依存せず再現可能

## 実行

全実験とFig.1--8生成:

```bash
bash scripts/run-spir-full.sh
```

このMacでの試走から約15時間を見込みます。

小規模検証:

```bash
bash scripts/run-spir-small.sh
```

## 出力

```text
out/spir-n1000000/raw_results.csv
out/spir-n1000000/phi_sweep_summary.csv
out/spir-n1000000/lambda_sweep_summary.csv
out/spir-n1000000/alpha_sweep_summary.csv
out/spir-n1000000/figures/fig1_er_phi.png
...
out/spir-n1000000/figures/fig7_spir_phi0.3_lambda.png
out/spir-n1000000/figures/fig8_spir_alpha.png
```

作図コードは[plot_spir_figures.py](../../notebooks/plot_spir_figures.py)、Java実装は`app/src/main/java/observermodel/spir/`にあります。
