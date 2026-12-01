# 新旧SF比較を初期100人で再実行（2026-11-10、計算中）

ユーザーの明示依頼：「新旧SFの比較を初期感染者数100でやり直してほしい」。完成済み初期1人版の設定を引き継ぎ、初期人数だけ100へ変更。今回はN100000のみ。Fig2(b)の4サイズworkerは別件で、停止・変更していない。

## 条件

ER4/SF4/ER8/SF8、旧SF/離散べき則CMの新SFで、保存済みの同じgraph/maskを使う。新旧ごとに同一の前回graph hashを確認し、再生成しない。phi0/.1/.3/.5、P0.. .99・.01刻み、SIRとSPIRの6率比、3介入、各1000回。SIR mu1、SPIR mu合計2と元のlambda/mu比を保ち無介入1辺確率Pを揃える。

初期100人は非observerから一様・重複なし・同時に選ぶ。SIRはI、SPIRはP。全初期感染の後にSIRの初期検知。引き金I包含、自己発症時発動、Q/R後の監視、Q P/Iの病期進行と感染経験者算入は同じ。新CMのループ・平行辺と人単位の検知/処置も前回同様。初期1人の感染結果を100人版へ変換・再利用しない。

## 実行と再利用

- 旧SF版：`out/initial100_r1000_legacy_20261110/`。元の初期100人・100回全28000条件の280万outcomesを最初の100回として保持し、追加900回。Fig2(b)の同じN100000・初期100・phi.1/.3・ER4/SF4・モデル1等率の完了検証済みstageも再利用可能。prefix100と重なる分を除き1条件あたり900追加再利用と数える。coarse/fineの検証markerとrawhash、graph/maskhash、最初の100行一致を全て確認し、まだ計算中のstageは使わない。再利用数は`additional_reuse.json`とexperimentで更新。
- 新CM版：`out/initial100_r1000_cm_20261110/`。SF14000条件×1000=1400万新規。ER1400万は新しい初期100人旧版から検証後に共用し、独立2標本とは数えない。
- 各版2800万outcomes、異なるoutcomesは合計4200万。新規数は旧版の追加再利用状況で変わる。最初の旧100回280万とER共有分を二重計上しない。

同じkernel/runnersを使用し、変更は初期人数の引数、検証の100node対応、図のラベル。新旧kernel自体は変更しない。初期nodeの比較は1000×100配列のhashを使い、条件を跨いだ同一seed/node列確認で巨大な配列を保持しない。source/classes、事前予想`predictions.json`、review、graph/maskと再利用元hashをfreeze。

## 検証gate

全Gradle test、旧版の独立4node CTMC24万試行とN2000初期100の直接1000回/100prefix追記/300から再開の完全一致。新CMは既存の多重辺確率式・独立CTMC照合を再実行し、初期100の単純graphで旧/新kernel7200組の軌跡・状態完全一致を追加。さらに新CM N2000・初期100・420条件×100回のpilotを全raw確認してからproduction。pilot PDFは作らない。

初期100での人数収支はrecovered=100+transmissions、P0も100。各rawの100初期nodeの非observer/一意性と、その成分union上限を検査。全1000行、seed、率、平均/SD、observer分母/自己発症数、条件付き流行統計、prefix保存を確認。失敗時に止まる監督worker。

起動は承認済みランチャー固定route `--initial100-sf-compare`。旧worker PID63519、新CM PID63520（起動時）。両方3threads/Java2GiB。まずSTATUS/PROGRESS/GATES_VERIFIED/ERRORを確認し、重複起動しない。失敗後の再開は各出力先RESUME、停止は各STOP。12:47 JST起動後、旧版12:47:55、新CM12:48:06にgateを全て通過し本計算へ移行した。初期100の追加7200軌跡一致は`initial100_equivalence.log`にもPASS記録。

## 成果物（全条件検証後）

- 旧版`SIR_SPIR_initial100_r1000_97pages_ja.pdf`
- 新版`SIR_SPIR_initial100_CM_r1000_97pages_ja.pdf`
- 新旧重ね合わせ`CM_vs_legacy_comparison_22pages_ja.pdf`

元の初期100人97ページの本文96タイトル/拡大図位置を保ち、実測平均を1000回へ更新。初期1人の旧PDFへ上書きしない。表紙・本文・目次・比較図・検証文言を100人へ揃え、Type42字体を使用。両97ページと比較22ページを全native描画・文字検索で確認してからCOMPLETED。PDF未完成を完成扱いしない。

この比較でもgamma/次数分布/平均の合わせ方/単純化の有無が同時に異なる。生成法の1要因だけの効果と断定せず、単一graph/maskのMonteCarlo不確かさとgraph間変動を区別する。beta/tauの変化の証明とはしない。

関連：[完成した初期1人の新旧比較](INITIAL1_R1000_CM_COMPARISON_20261106.md)、[4phi Fig2(b)両初期人数](FOUR_PHI_FIG2B_DUAL_SEED_20261109.md)。
