# 初期1人の97ページPDF再現（2026-11-06、完成）

ユーザーが初期100人の97ページ版を初期1人で再現するよう依頼。[完成PDF](../../out/include_trigger_initial1_97_20261106/SIR_SPIR_initial1_97pages_ja.pdf)は97ページ、03:42 JSTに最終確認完了。

元PDFはDesktopへ移動した`newsystem_97.pdf`で、元出力先STATUSのchecksum c6ff81fe337f4c3dd78e51fac6e5c5ac23cf06da7242a871a367d06e4ecc909cと一致。初期100人の本文96ページの一覧を固定し、caseタイトルの初期人数だけを変更。表紙1枚＋本文96枚、拡大図の採用箇所とページ順を保持。拡大図の縦軸範囲は1人版の実測値に合わせた。

N100000、ER4/SF4/ER8/SF8、各100回、P=0.. .99・.01刻み、Phi0/.1/.3/.5、3介入、SPIRの6率比（lambda比1:1/2:1、mu比1:1/2:1/3:1、mu1+mu2=2）。引き金I包含、observer自己発症時発動、Q/R後の監視、隔離P/Iの進行と感染経験者算入を維持。SIR初期I、SPIR初期P。非observerから一様に1人を選び、早期終息を含む全試行平均。

`out/include_trigger_full_20261103/initial1/`の完了済み28000条件・280万試行分を再利用した。新しい感染simulationは起動していない。両初期人数のexperimentを全項目比較し、差はinitialだけ。全rawのhash・回数・整数収支・成分上限・初期node・seed・率・平均/標準偏差・大流行確率/条件付き規模・observer分母を再確認。48条件×100組で、1人版の初期nodeが100人版の最初の初期nodeに対応することも確認した。

最終PDFは同じfontをType42で埋め込み、日本語・英字の検索/抽出と全97ページ描画を確認。既定Type3の結合版は文字抽出が壊れたため最終品に採用しなかった。全ページのcontact sheetと個別ページ1/15/79を視覚確認。空白ページなし。実験データの変更ではない。

再開時は`out/include_trigger_initial1_97_20261106/COMPLETED.json`、`audit.json`、`verification.json`、`pdf_verification.json`、`page_correspondence.csv`、READMEを読む。source/元100人PDF/元データは上書きしていない。最終SHA256は61d72617c2b9b32b3c60ad27bf67d040517e10ecb0a4b88489fa7729536248e2。
