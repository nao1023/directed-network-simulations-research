# 4つのphiでFig.2(b)形式を作成：初期1人と100人（2026-11-09、実行中）

**2026-11-10追記：10万ノードの先行確認版7ページを作成済み。** [PDF](../../out/fig2b_four_phi_N100000_coarse_preview_20261110/Fig2b_four_phi_N100000_initial1_and100_coarse_7pages_ja.pdf)。ER/SF、4phi、両初期人数、先行21P×各1000回の336条件/336000既存outcomesを全rawhashとCCDF countsまで再確認した。全7ページのnative描画・日本語抽出済み。pilotではなく完了済みproduction stageの先行図。全4サイズ・.01刻みの最終25ページとは区別する。初期人数比較の実例：ER4・phi=.3・P=.55でR>=.01は初期1人69/1000、初期100人1000/1000（今回の有限標本）。これはbeta変化を示すものではない。

ユーザーは以前のphi=.05/.1/.2/.3で感染規模の上側累積分布を作るよう依頼し、初期人数の違いを説明したところ「初期100人と1人でどっちも」と明示した。比較精度を揃えるため両方各1000回にする旨を伝えて実行を開始。元の4サイズ・両network・SPIRモデル1を維持。

## 設定と出力

N100000/200000/400000/800000、ER4と保存済み従来SF4、phi.05/.1/.2/.3、初期Pの1人/100人、各1000回、P0.. .99・.01刻み。mu1=mu2=1、lambda1=lambda2=(1-P)^(-1/2)-1。非observerから同時初期化。引き金Iを含め全隣人隔離、自己発症で発動、Q/R後も監視、Q P/Iは進行して感染経験者へ算入。新CM版・SIR・他の介入/率比を混ぜていない。

全6400条件・640万試行分、43万5600再利用、596万4400新規。初期100人の元100回はrun0..99として全条件で残し900回追加。初期1人では同じN100000・phi.1/.3の既存100回と、検証済みcoarse1000回を再利用。重なる100-prefixを二重計上しない。初期100人の結果を1人版へ変換しない。

各Nと初期人数で別cacheを使用。元graphとobserver配置を共用し、P・初期人数に関する元seed namespaceを保持。平均単位は固定graph/maskに条件付けた1000流行試行。独立graph1000個の平均とは扱わない。

出力先`out/phi_four_fig2b_dual_seed_20261109/`。完成後のPDFは`Fig2b_SPIR_four_phi_initial1_and100_25pages_ja.pdf`、25ページ（条件1、N/graph/初期別の4phi図16、両初期人数の同一P重ね合わせ8）。PNG24枚、全実測CCDF counts、rawとsource/graph/mask hashを保持。完成前のPDFを最終品として出さない。

## 検証と実行

事前予想`predictions.json`、review`CODE_REVIEW.md`を本計算前に保存。kernelは以前の検証済み版とhash一致。runnerはphiの2桁対応・初期人数必須・欠けた100-prefixの扱いを追加し、感染kernelやnetworkを変えていない。全Gradle test、独立4node CTMC24万試行、N2000・全4phi/両graph/両初期人数/P0,.35,.70,.99のpilotをgateとする。

pilotは64条件×1000=64000unique軌跡。直接1000回・100回prefix+900追記・300回から再開を全raw列照合。実行総数172800で、productionへ合算しない。pilot PDFは作らない。

保存8graphについてhash、実測平均次数、単純性、成分label/サイズの一致、observer数/hashを再確認。各本計算stage終了時に全rawの回数・seed・人数収支・初期node非observer/重複なし・seed成分上限・observer分母/自己発症数・率・平均/SDを検証。全実測CCDFの整数tail countsと、survival identityによる平均Sの再構成も検査。失敗時停止する。

coarse21点を全4サイズ・両初期人数で先行し、その後fine79点。全検証終了後に25ページを自動作成し、全ページのnative描画・日本語検索も検査する。

起動済み監督worker PID48689（起動時）。承認済みランチャーの固定route：`/bin/bash scripts/run-size-comparison-20261105.sh --fig2b-four-phis`。heap2GiB・2threads。他workerは変更・停止しない。重複起動しない。STATUS/PROGRESSを先に読む。失敗時は修正を検証後workspace RESUME、停止指示は当該出力先STOPのみ。全完了はCOMPLETED.jsonで確認する。

## 分布の解釈

全試行を分母にPi(s)=Pr(Rinf>=s)、s=S/Nをlog–logで描く。Sは初期人数を含む。1人と100人を混ぜず、両方の表示Pを同じにする。表示Pは初期1人の操作的なevent-frequency crossingと±.05から選ぶ探索用。中央を真のPcと断定しない。灰色-1/2はER基準の目安で、fitしていない。SFの理論指数ともしない。

帯は点ごとのWilson95%区間で、graph間・曲線全体同時区間ではない。Pi.001は1回に相当。初期100人の合計分布を初期1人の理論へ直接当てはめない。beta/tau/Pcの数値fitは本件で実施せず、まず分布・P/N依存を確認する。

## 同時に共有されたUI表示について

ユーザーは「This content can't be shown / biological research / Trusted Access」の画面文言を共有し、対処を質問した。OpenAI Docs skillで公式help記事20001326を確認して説明済み。この通知のみで利用規約違反が確定した意味ではなく、理由はここから断定できない。feedback/supportへ文面・日時/JST・モデル/製品・研究概要を伝える手順、所属機関で公式Trusted Access申請を確認できること、ここから承認/解除はできないことを案内。制限回避の方法は提供していない。これはツールのauto-reviewが計算起動を拒否した記録ではない。

関連：[CCDFの定義と前の確認図](OUTBREAK_CCDF_FIRST_20261109.md)、[Watanabe論文](WATANABE_HASEGAWA_MASK_2022_READING_20261109.md)。
