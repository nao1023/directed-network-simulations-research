# 初期100人・旧SFで臨界指数を測る専用研究

2026-11-10ユーザー明示：「臨界指数を割り出すためのシミュレーションのプランを立て、その通りに実行。初期感染100人、SFは旧SF」。

計画全文：`out/critical_exponents_initial100_legacy_20261110/PLAN.md`。
新出力：`out/critical_exponents_initial100_legacy_20261110/`。
既存の4サイズFig2(b)、初期100人の新旧SF97ページ比較を停止・改変していない。新しいfocused workerを独立起動。8CPUの既存負荷を考慮し1thread・nice10・Java1.5GiB。

## 固定条件と測定

ER4／旧SF4、phi.05/.1/.2/.3、SPIRモデル1、mu1=mu2=1、lambda1=lambda2=(1-P)^(-1/2)-1。非observerから100人を重複なく同時にPへ置く。引き金I包含、自己発症発動、Q/R後監視、Q P/Iの病期進行・算入を維持。観測量は全平均、qと条件付き規模、上側累積、分位・分散。100-seedの累積傾きから一人seed用tauへ換算しない。

beta主推定はqの飽和、3cutoff感度、初期100の床、隣接Nの平均R差10%以下を確認した点で行う。Pcも未知としてprofile。beta1固定、弱い補正、fit窓、Pc境界、N、独立graphの変動を比較。最低6Pが必要。epsilon範囲が3倍未満などは不安定と明記。固定graph内trial bootstrapとgraph-block bootstrapを分ける。真の無限サイズ指数の自動確定はしない。

## 段階・規模

1. 完了済み旧4サイズ研究の初期100人100回rawを再hash・再集計してPを選ぶ。planningとproductionを区別。
2. 小系CTMC、N2000 pilot、元runnerとの軌跡一致、追記・再開一致、人工既知指数で解析コードを検算。
3. N100000/400000/800000、各graph/phi9P以内、各1000回。observerなしER SIR基準も各N9P。
4. 近傍6P以内を同3サイズで細分。選択は段階開始前に保存。
5. 独立graph+maskを各N2組追加し、7P以内で各1000回。確認用graphを観測する前にPを固定。

最大723条件・723000試行分。一致する完了1000回／100回prefixをhash・graph・mask・初期100政策照合後に再利用し、重複計算を減らす。原graph0＋独立2組で3組。3サイズ/3graphで十分性を保証しない。判定不能条件も残す。

## 起動・検証

専用launcher `scripts/run-critical-exponents-initial100-20261110.sh`。
承認済み共通launcher route `--critical-exponents-initial100`。
worker PID69547（起動時）、2026-11-10 15:19頃起動。
Gradle test成功。15:21:06 JSTに`GATES_VERIFIED.json`完成。独立CTMC240000試行、N2000・32条件×100試行、元runnerとの全行一致、100→200追記・137行checkpointから200まで再開一致、独立graph/maskとphi0 SIRを検証。
解析の人工指数検算はbeta1.7とPc.31を再現。さらに人工63条件・3N・3graphの全解析/MC/graph-block出力を検算し、真beta1を0.9986〜1.0027に再現。これは人工データであり感染simulationの研究結果ではない。
15:21:16 JSTにN100000のobserverなしSIR基準の本計算へ移行。まずSTATUS/PROGRESS/ERROR/各stage_VERIFIEDを確認し重複起動しない。失敗時は当該workerだけ停止する。

## 成果物

`critical_exponent_discovery_ja.pdf`、`critical_exponent_refinement_ja.pdf`、最終`critical_exponent_final_ja.pdf`。段階全raw検証後のみ解析し、各PDFをnative全ページ描画・日本語抽出で確認。`exponent_estimates.json`、`measured_statistics.csv`、`graph_uncertainty.json`、全raw・100初期node・seed・hash・P選択ログを保存。完成は`COMPLETED.json`と最終PDFの両方で確認する。

beta値・指数変化はまだ研究結果として確定していない。初期100の有限サイズ効果と旧SFのN依存cutoffを含め、測定できる有限範囲の有効指数と真の臨界指数を区別する。
