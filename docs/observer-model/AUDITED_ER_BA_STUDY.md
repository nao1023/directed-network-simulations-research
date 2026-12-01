# 事前精査付きER・BAのSIR/SPIR比較（N=100000）

2026-10-27のユーザー指定。現在の実行状況・成果物は `out/audited_observer_er_ba_n100000/` に保存する。RRは含めない。

## 固定した条件と事前確認

- N=100000、各点1000回の流行平均。各network typeで固定した1graphを使用。
- 初期感染者は非observerから一様に1人。SIRはI、SPIRはPから開始。
- observer割合Φ=0.1,0.3,0.5。各Φの配置は掃引中固定。
- 目標平均次数4。ERはG(N,p), p=4/(N-1)。実測は3.99516、巨大連結成分は98020/100000=0.98020。
- BAはm=2、初期triangle。辺数2N-3、実測平均次数4-6/N=3.99994、巨大連結成分は100000/100000=1。
- 単純グラフ・平均次数・巨大連結成分を流行前に確認し、使用するgraphそのものをbinary保存した。ネットワーク監査CSVとSHA256も保存。
- seed基準は20261027。実行時コードのsnapshotを保存。

ERの実測平均次数を厳密に4と偽らない。指定期待値4からの変動は、simulation前に定めた許容幅0.03以内だった。巨大連結成分は介入前の元graphの指標なので、同じgraph上のΦ変更では変化しない。

## 感染・検知・隔離

observerは隣のIを検知すると、そのI以外の全隣人と自身を即時に隔離・防御する。Pは不可視なので、SPIRではPからobserver自身が感染し、他者へ感染させることができる。

Sの隔離は以後の感染を防ぐ。P/Iの隔離は以後の伝播を止め、P→I→Rは継続する。隔離された感染者、感染したobserverもR∞に含める。元graph上の監視は隔離・回復後も維持する。検知のきっかけとなったIの既存の隔離状態を解除することはない。

SIRの回復率μ=1。SPIRは以前の率配分条件と同じく、(μ1,μ2)=(0.5,1.5),(1,1)。これは率の算術平均固定であり、平均感染期間を固定する条件ではない。

λ掃引では全モデルでλ=λ1=λ2を共通にする。P掃引では、同じPになるようにモデルごとにλを逆算する。各SPIR内ではλ1=λ2。

- SIR: P=λ/(λ+μ)
- SPIR: P=1-[μ1/(λ1+μ1)][μ2/(λ2+μ2)]
- λ1=λ2のとき、λ={-(μ1+μ2)+sqrt[(μ1-μ2)^2+4μ1μ2/(1-P)]}/2。

λ掃引の差には感染期間による1辺感染力の差も含まれ、検知遅延だけの効果とはしない。P掃引とも区別する。

## Observerの3分類

感染したobserver Oについて、実際の感染元を記録した感染木で分類する。

1. Oから誰にも感染しなかった。
2. Oから隣人へ感染したが、Oが感染させた隣人からの再伝播はなかった。
3. Oが感染させた隣人から、少なくとも一度再伝播した。

検知されたIを隔離しない規則のため、そのIが検知後に再伝播する場合がある。これも3へ含め、検知前に再伝播したOと、検知後だけ再伝播したOを別カウントする。実際の伝播は必ずその伝播元自身の隔離より前であり、隔離後の伝播が起きた場合はコードがエラーで停止する。

- (①+②+③)/全observer = 感染observer/全observer。
- 感染observerが1人以上なら、(①+②+③)/感染observer = 1。
- 感染observerが0人の場合、条件付き割合は未定義。「0%,0%,0%で合計100%」とはしない。
- ③検知前あり + ③検知後のみ = ③。検知前と後の両方があるOを二重計上しない。

前回の「observerの閉近傍の外へ出たか」という分類とは異なる。今回は隣人から誰かへ再伝播したかで分類するので、三角形内の再伝播も③。分類は実際の転送履歴であり、隔離の因果寄与そのものではない。

## 予想・精査・検証の順序

1. `predictions.json` にネットワーク、ゼロ感染率、SIRのobserver非感染、3分類、曲線の定性的な予想をsimulation前に記録。
2. `CODE_AUDIT.md` に更新箇所とモデル上の意味を記録。観測イベントが乱数を消費せず、過程を変えないことも確認。
3. 4nodeの独立な全状態CTMCとの照合、隔離・再利用・SIR一致の既存テスト、3分類の新規テストを含む全JUnitを実行。
4. 実際のN=100000 graphで72条件×20回の試走。試走を1000回データへ混ぜず、別フォルダへ保存。
5. 本計算の各試行で初期observer除外、R∞の成分上限、SIR observer非感染、ゼロ感染率の初期1人、3分類合計、隔離後伝播禁止をチェック。
6. 図と立ち上がり数値を集計し、事前の予想と照合。予想と違う曲線を、予想に合うよう改変しない。

## 立ち上がりの定義と刻み

全体走査はλ=0..2を0.05刻み、P=0..0.90を0.05刻み。主指標は「平均R∞が1%へ達する点」。この点を挟む区間付近を0.005刻みで追加計算する。必要なら範囲を拡張し、再度区間を細分化する。

1% crossingは隣接する実測平均間の線形補間。bootstrap 500回の95%区間と実測bracket幅を併記。0.1%/5% crossingも感度指標として記録する。刻みより細かい補間値を厳密な実測臨界点とは呼ばない。

これは有限Nの操作的な立ち上がりであり、無限Nの臨界点ではない。95%区間は固定graph・observer配置に条件付けた試行間の変動を測り、graph間の変動を含まない。

## 出力

`out/audited_observer_er_ba_n100000/`

- `predictions.json`, `prediction_checks.csv`: 事前予想と事後照合。
- `network_audit.csv`, `network_sha256.json`, `networks/`: 使用graphの検証・保存。
- `CODE_AUDIT.md`, `source_snapshot/`: 精査内容と実行時コード。
- `plan_coarse.csv`, `plan_refine*.csv`: 全実測点。
- `points_r1000/*.csv.gz`: 各条件1000行の生データ、乱数seed、初期node、最終感染数、observer3分類。
- `points_r20/`: 試走専用。本結果に混ぜない。
- `results.csv`: 全条件の統合集計。全observer分母と感染observer分母の両方。
- `onset_values.csv`: 0.1%/1%/5% crossing、95%区間、bracket。
- `onset_hypothesis_comparison.csv`, `observer_hypothesis_comparison.csv`: 予想と比較する差。
- `verification.json`: 条件網羅、換算、分類の会計等。
- `figures/`: 巨大成分、λ/P対R∞、立ち上がり拡大、observer感染率、3分類。
- `audited_observer_report_ja.pdf`: 条件・予想・検証・図・立ち上がり表を統合。

## 再現手順

新しい出力先を指定する。以下の`out/audited_observer_rerun`を一貫して使う。

```bash
./gradlew test
./gradlew :app:runAuditedObserverStudy --args="--stage=preflight --out=out/audited_observer_rerun"
.venv/bin/python notebooks/audited_observer_study.py plan --out=out/audited_observer_rerun
./gradlew :app:runAuditedObserverStudy --args="--plan=out/audited_observer_rerun/plan_coarse.csv --out=out/audited_observer_rerun --runs=1000"
.venv/bin/python notebooks/audited_observer_study.py refine --out=out/audited_observer_rerun
./gradlew :app:runAuditedObserverStudy --args="--plan=out/audited_observer_rerun/plan_refine1.csv --out=out/audited_observer_rerun --runs=1000"
# refineを再度実行し、追加点があればplan_refine2以降も同様に計算する。
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/audited_observer_study.py report --out=out/audited_observer_rerun
```

各条件のrawファイルを原子的に保存するので、同じ計画の再開時には完了した条件を再計算せず利用する。判定に使う3分類はrawの整数値から再検証できる。

## 完了時の検証結果

粗走査1080条件＋追加477条件、計1557条件・1,557,000試行が完了した。全36曲線の1% crossing bracketは0.005、bootstrapは各500回全て有効。全JUnit56件成功。全条件で3分類・分母・換算・SIR observer非感染・感染率0の初期1人を検証し、source/graphのchecksumも照合した。

初回のPDFは23ページ。条件・予想照合・巨大成分・λ/PのR∞比較・拡大図・observer感染率・3分類両分母・③の検知前後・立ち上がり数値表を含む。その後、24〜31ページに各図の日本語説明を追加した。λ→Pに換算したonsetとP軸で直接測ったonsetは、18組すべてで95%区間が重なることも確認した。

予想と違う点も保存している。例えばBA Φ=.3 SPIR μ1=1のP軸1% crossing点推定はSIRよりわずかに高いが、CIは重なっており、これをコードエラーや有意な逆転と断定しない。

## Φ=0の追加比較

同じ保存済みER・BA graphを用い、observerなしのP–R∞比較を追加する。出力先は `out/audited_observer_er_ba_n100000/phi0/`。N=100000、初期感染者1人、各点1000試行、P=0..0.90を0.05刻み、SIR μ=1とSPIR (μ1,μ2)=(0.5,1.5),(1,1)の全114条件。平均は早期終息を含む全試行を対象とする。

追加計算前にgraphのSHA256を元研究と照合し、別実装で平均次数・全連結成分・単純性を再確認。実行器のobserver割合が従来は0.1,0.3,0.5に固定されていたため、計画ファイルから読み取るように修正した。過程の遷移コードは変更していない。Φ=0の出力・再開、通常過程との診断版の一致、3node star上の独立なLaplace変換による照合を加えた全59テストが成功し、24条件×20試行の試走も別データとして検証した。

同じPでも、感染源ごとの感染期間を共有する複数の辺は独立ではない。SIRとSPIRの感染期間分布の違いは大流行確率に影響し得るため、observerなしで曲線が完全一致することを検証条件にはしない。`predictions.json` にこの予想を本計算前に記録し、代表点について全試行平均、大流行確率、R∞≥1%の試行に条件付けた平均規模を分けて比較する。この追加図では数値の立ち上がり点は推定しない。

`phi0/phi0_P_Rinf.png` と2ページの `phi0/phi0_P_Rinf_ja.pdf` を作成し、元の説明付き31ページPDFにも32〜33ページとして追加する。元の31ページは `audited_observer_report_ja_before_phi0.pdf` に保存する。

```bash
.venv/bin/python notebooks/audited_phi_zero.py prepare
./gradlew :app:runAuditedObserverStudy --args="--plan=out/audited_observer_er_ba_n100000/phi0/plan_smoke.csv --out=out/audited_observer_er_ba_n100000/phi0 --runs=20 --parallelism=8"
.venv/bin/python notebooks/audited_phi_zero.py validate-smoke
./gradlew :app:runAuditedObserverStudy --args="--plan=out/audited_observer_er_ba_n100000/phi0/plan_phi0.csv --out=out/audited_observer_er_ba_n100000/phi0 --runs=1000 --parallelism=8"
MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/audited_phi_zero.py report
```

`prepare` は本計算データが既にある場合は停止し、事前予想を後から上書きしない。再開時は計算とreportのみ実行する。

## Φ=0：初期感染者100人との比較

初期感染者を重複なしで一様に100人選び、SIRはI、SPIRはPとして同時に配置した。前回と同じgraph・率・P刻みで114条件×100回、計11400試行を追加した。前回の初期1人×1000回の結果と重ねた比較専用1ページPDFは `out/audited_observer_er_ba_n100000/phi0_seed100_r100/phi0_initial1_vs100_P_Rinf.pdf`。既存PDFは変更していない。

本計算前の予想・実装精査を保存し、全62テストと24条件×20回の試走を確認した。生データには全100人の初期node IDを記録。全試行で初期nodeの重複なし、感染者数と伝播回数の会計、初期nodeが属する連結成分の和による上限、P=0で感染者100人、平均・SD・95%区間、元データとgraph/sourceのhashを検証した。P=.5/.7のER・BAおよび両SPIRで、SIRとの差が初期1人の場合より縮小した（8比較すべて）。再作図は `MPLCONFIGDIR=/private/tmp/sir-observer-mpl .venv/bin/python notebooks/compare_phi0_initial_seeds.py report`。
