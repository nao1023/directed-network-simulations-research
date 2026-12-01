# 新CM・初期1人：細密補償CCDF1000回と先頭10ページ10000回

ユーザーの連続指示（2026-11-10）：初期100人の旧/新97ページ比較は停止、臨界指数専用計算はそのまま継続、今後新規のSFは新CMを採用。ER4/SF4・初期1人・4phiのFig2(b)を細かいPで描き、縦軸にsqrt(s)を掛けて水平区間を見たい。ERの範囲は以前の赤〜黒。続く回数指定の**最終訂正は「10000回へ変更するのは10ページPDFのみ」**。細密図を10000回にしない。

共通出力：`out/initial1_newCM_denseP_and_first10_20261110/`。計画・事前予想・レビュー・凍結source/classes・graph/mask監査・独立照合記録はこのfolder。N100000、初期1人、一様な非observer。新SF4/8は完成CM1000回版の保存graphをそのまま使う。SF4 kmin2,kmax316,gamma2.6119273018983824、実測平均4.01030。SF8 kmin4,kmax316,gamma2.7460489539189243、実測平均7.98826。平均を後から強制しない。全SFの次数列とstub pairingをPythonで独立再構成・一致確認した。

## 細密図：各条件1000回

出力`dense/`。ER4・新CM SF4、phi.05/.1/.2/.3、SPIRモデル1等率mu1=mu2=1。I検知・自己発症・引き金I包含・Q/R後監視・Q P/I進行を維持。横軸s=S/N、縦軸sqrt(s)*Pi(s)、Pi=Pr(R>=s)、全試行を分母にする。

ER範囲：phi.05 [.25,.30]、.1 [.30,.35]、.2 [.40,.45]、.3 [.50,.55]。刻み.001・両端込み各51P、計204条件。**ER204条件は全raw・CCDF検証済み**。9ページ先行PDF `dense/compensated_CCDF_ER_completed_ja.pdf`、全9ページnative描画/日本語抽出済み。先行版はERのみでSF完了版ではない。

新SFはcoarse21Pから独自に探索範囲を選び.001で測定。両graphとも形状診断に基づく候補±.002以内を.0002で追加（ERは指定範囲外へ出さない）。最大660条件/660000試行分、重複除く。最終 `dense/compensated_CCDF_final_ja.pdf`。全曲線色バー、P範囲4分割図、補償前Pi、曲率診断を含む。水平化は指数-1/2の基準を見るもので真のPcを確定しない。新SFへER指数を強制しない。

## 先頭10ページ：各条件10000回

出力`first10/`。元97ページ版viewerページ1〜10の内容のみ：表紙、共通条件、ER4/SF4/ER8/SF8監査、observerなし4比較。phi0、1SIR+6SPIR率比、100P（.00〜.99刻み.01）、2800条件×10000=2800万試行分。完成1000回の280万outcomesをprefixとして保持し2520万追加する。元97ページ全28000条件を再計算しない。

最終 `first10/SIR_SPIR_initial1_CM_r10000_first10pages_ja.pdf`。古い1000回PDFを上書きしない。全10000行と元1000行prefix一致、率/seed/分母/平均/SD/CCDFを検証した条件だけを描く。最終全10ページnative描画・日本語抽出を実施する。

## 小規模gate・起動・表示改訂

Gradle test成功、単純graph24000軌跡一致、多重辺2node感染確率60万試行、独立多重辺CTMC照合、N2000・32条件100回pilot、旧CM runnerと新phiでの単純graph runner一致を確認。さらに4条件で直接10000と1000prefix+9000、1457行から再開が全行一致。pilot PDFなし。`GATES_VERIFIED.json`完成後18:12 JST頃に2本の本計算を開始。

起動route：共通launcher `--initial1-newCM-dense-first10`。細密図2thread、先頭10ページ3thread。first10 launcher PID74633、denseは表示の色バー修正後75243でcheckpoint再開（起動時PID）。必ず各STATUS/PROGRESS/ERROR/COMPLETEDとstage_VERIFIEDを確認し重複起動しない。

`RENDER_REVISION.json`：曲線と色バーで同じ切り詰めviridisを使う表示上の修正。数式・kernel・classes・graph・rawは変更なし。旧source_snapshotと旧renderer/hashを保存し、active rendererだけ凍結hashを版更新した。denseのみ一時停止・再開、first10/臨界指数/既存Fig2(b)は停止していない。停止traceは`renderer_revision_stop_trace.txt`へ保存し、稼働中ERRORとは区別。

初期100人の旧/新97ページ比較2本は`USER_STOPPED.json`とSTOPで明示停止済み。再開しない。既存の4サイズFig2(b)は従来のgraphを保持して継続しており、新CMの本データに混ぜない。臨界指数専用はユーザー指定通り初期100・旧SFで継続。新規SFのデフォルトはAGENTSにも記録した。

## 18:37 JST完成追記：細密図

`dense/COMPLETED.json` complete=true、16ページPDF `compensated_CCDF_final_ja.pdf`完成。612条件/612000試行分（74000再利用、538000新規）、各1000回。全raw/CCDF検証、全16native描画・日本語抽出、checksum一致。ER/SFのoverviewと細分ページを目視確認。source表示色バーと曲線の対応は修正済み。新SFの上向きが直ちに超臨界を意味しないことをSF_INTERPRETATION.mdへ記録。真のPcは未確定。先頭10ページ10000回版は計算継続中、完成扱いにしない。
