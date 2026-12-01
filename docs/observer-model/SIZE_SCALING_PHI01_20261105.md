# SPIRモデル1・Φ=.1のER/SFサイズ比較

2026-11-05にユーザーがN=10万/100万/1000万、ER/SF平均次数4の比較simulationと図を依頼。外出中の自動計算を希望し、承認を最初にまとめる指定。

出力先は`out/size_comparison_phi01_20261105/`。`scripts/run-size-comparison-20261105.sh`の長時間ワーカー起動が承認済み。caffeinate付き独立セッションで動き、検証・計算・作図は同じ承認済みプロセスで実行する。追加のyesを求めず、失敗時は停止してworkspace RESUMEを待つ。workerが存在するのに重複起動しない。

未指定条件は直近に合わせ、初期非observer100人固定、各100回、mu1=mu2=1、lambda1=lambda2、無介入Pを0.. .99の.01刻みと明示して開始した。引き金Iも含む全隔離・observer自己発症発動・Q/R後も監視・隔離P/Iの病期進行と感染経験者算入を維持。初期人口比はNで変わる。

各network種類/サイズにつき固定graph1個。SFは元の指数3目標・cutoff sqrt(N)・次数和補正/修復/20E中立swap。生成手順は変えていない。複数JVMの同時保持を避ける構成でメモリを抑える。実機16GiB、heap6GiB、シミュレーション1thread。サイズ間でSFのcutoffと2次momentも変わる点を解釈に含める。

独立4node CTMC240000試行、N2000 pilot24試行を通過。pilot PDFは作らない。10万nodeの200条件・20000試行分は完全一致する元rawをhash確認して再利用、新規40,000試行分が100万/1000万。各サイズの平均の分母は100で、既存データを追加独立標本として倍加しない。

全サイズの21点（0.05刻み＋.99）を先行し、その後残り79点を埋める。目標は全600条件の60000試行分。未完了を全点完成と案内しない。`comparison_current.png`は完了点数付きの自動更新図。`PLOT_STATUS.json`で進捗、`STATUS.json`で段階を見る。最終`SPIR_ER_SF_size_comparison.png/.pdf`は`COMPLETED.json`で確認する。詳細条件・来歴・修正履歴は出力先README。

18:54 JST時点で10万nodeの21点×2種類を検証済み、100万nodeの本計算が進行中。1000万nodeは後続。これは時点情報なので必ず現在のSTATUS/PLOT_STATUSを読む。
