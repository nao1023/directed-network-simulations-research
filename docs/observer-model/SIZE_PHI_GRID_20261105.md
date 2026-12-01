# 4サイズ×4PhiのSPIRモデル1比較

**2026-11-06 03:03 JSTに全条件完了**。32曲線×100点×100回=320000試行分（新規260000、既存再利用60000）。全8段階のraw検証記録、最終CSV全3200行と反復数、最終PDF checksum/5ページを03:09に再確認済み。[完成PDF](../../out/size_phi_grid_20261105/SPIR_size_phi_comparison.pdf)、[完成図](../../out/size_phi_grid_20261105/SPIR_size_phi_comparison.png)。以下の起動・進行中記述は実行当時の記録として読む。別の10万/100万/1000万・Phi=.1の計算とは区別する。

2026-11-05追加依頼：ER/SF平均次数4、N=10万/20万/40万/80万、Phi=.05/.1/.2/.3。直近と同じ初期100人固定・各点100回・mu1=mu2=1・lambda1=lambda2・P=0.. .99の.01刻み。引き金I包含・全隔離、observer自己発症とQ/R後の監視、隔離P/Iの進行と感染経験者算入を維持する。

出力`out/size_phi_grid_20261105/`。前の`out/size_comparison_phi01_20261105/`（10万/100万/1000万・Phi=.1）は継続。追加ワーカーはheap2GiB・2threadで、前回の承認済みランチャーの`--phi-sizes`経路から起動した。追加ワーカーを重複起動しない。

32曲線・3200条件・32万試行分。10万nodeのPhi=.1/.2/.3の6万試行分は条件・checksum一致を確認して再利用し、新規26万試行分。独立小系24万実行・pilot96実行・元軌道replay72実行は別枠で、主結果へ追加独立標本として合算しない。Phi=.05の記録を.1へ丸めないようrunnerのPhi精度を小数2桁へ修正し、感染kernelは不変。

同じN/種類で共通の固定graph1個を使い、Phi別の元namespaceでobserverを配置する（入れ子ではない）。初期人口比とSF cutoffはNで変わる。100回の区間は固定graph内の流行乱数変動で、独立graph間の区間ではない。

全サイズの先行21点（.05刻み＋.99）をそろえてから残り79点へ進む。`comparison_current.png`は4行Phi×2列networkの更新中図、`comparison_phi_0p05_current.png`等4枚はPhi別。最終5ページPDFは`SPIR_size_phi_comparison.pdf`。全完了は`COMPLETED.json`と段階別verificationで確認する。pilot PDFは作らない。

実行前の予想・精査・ソース/クラスfreeze・graph/mask/raw監査の詳細は出力先README、`predictions.json`、`CODE_REVIEW.md`。現在の段階はSTATUS、完成した条件数はPLOT_STATUS。検証失敗は停止し、同じ承認済みsupervisorがworkspace RESUMEを待つ。前のワーカーへのSTOP/変更と混同しない。

21:36 JST確認：独立小系・pilot96件、既存72軌道の全列一致を通過。継承した173classも元のfreezeとhash一致。10万nodeの全4Phi×ER/SFの先行21点を検証済み、20万nodeの本計算が進行中。集計済み221/3200条件。これは時点情報で、最新のSTATUS/PLOT_STATUSを優先する。
