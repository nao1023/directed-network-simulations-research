# Fig.2(b)の目的・分かること・限界・次の検証

2026-11-10、ユーザーの「全てまとめてPDFを作成」に対応した14ページの説明資料。

成果物：`out/fig2b_explanation_20261110/Fig2b_why_what_we_know_and_next_steps_ja.pdf`。

平均と分布の違い、上側累積分布の読み方、ER4の4phi比較、初期1人/100人の実測比較、判定済み/未判定の区別、betaと分布の傾きの違い、次の検証順、従来SFの参考図を収録。実測と架空例・模式図を区別。4phi比較は実施済みだが、指数変化の数値判定は未実施と明記している。

検証済みcoarse stageのN100000・2graph・4phi・両初期人数・21P・各1000回、336条件/336000既存試行を参照。全raw hash、CCDFの整数countsと平均整合性、例の計算を再検算。ER phi.3 P.55の1000人以上感染は初期1人69/1000、初期100人1000/1000。有限標本の観測である。新規感染simulationや指数fitは追加していない。全研究の完成版とは区別する。

14ページ全てをPDFKitでnative描画し、日本語抽出・空ページ不在を確認。Ghostscriptでも14ページを確認し、全ページのレイアウトを目視点検。検証記録、checksum、再生成scriptは同じ出力フォルダの`COMPLETED.json`等を参照。

参考：Watanabe & Hasegawa, Physica A603 (2022)127760、Fig.2(b)・IV節。https://arxiv.org/pdf/2112.06589 。累積傾き2−tauとbetaを同一視しない。動的observerモデルへの静的percolation対応は未証明。

既存の4サイズFig2(b)および新旧SF・初期100人workerを変更・停止していない。
