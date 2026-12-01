# 初期1人・1000回平均の97ページ版と新CM比較（2026-11-10完成）

**11月10日04:10に旧SF版、04:11に新CM版と比較版が完成。11:09に実ファイルを再確認した。**

- [旧SF版・97ページ](../../out/initial1_r1000_legacy_20261106/SIR_SPIR_initial1_r1000_97pages_ja.pdf)
- [新CM版・97ページ](../../out/initial1_r1000_cm_20261106/SIR_SPIR_initial1_CM_r1000_97pages_ja.pdf)
- [新旧重ね合わせ・22ページ](../../out/initial1_r1000_cm_20261106/CM_vs_legacy_comparison_22pages_ja.pdf)

両COMPLETED.jsonがcomplete=true・all_raw_verified=true。旧/新各28000条件×1000回=2800万試行分。ER1400万を共用するため、合わせた異なるoutcomesは4200万。旧100回の280万も含む再利用分と新規分を区別する。97ページ版は全ページnative描画/日本語抽出済み、実ファイルのhashもCOMPLETEDと一致。比較版は実ページ数22を再確認。

旧97 SHA256 `1ea88d30012c764ccf29a94b39d93fc296f65448c7127f8acbe00c9961ed3700`、新97 `e24b109dc5ad668f243d269a540e5b5450025578a5b2d188114d37a74756e071`、比較22 `fbb977a50dc8d54a26bcbcde7e1aef09149f1afe2748ffade013c1fdf3cf7e21`。

以下は依頼条件と実行時の記録。「計算中」「完成予定」はその時点の記述で、現在の完了状態はこの節とCOMPLETED.jsonを優先する。

ユーザーは初期1人版の平均回数を100→1000へ増やすよう依頼し、続いて`sim/network/topology/undirected/CM.java`に沿ったSFでも97ページ版を作って従来SFと比べるよう追加依頼した。両方を実行中。既存の初期100人・サイズ比較は停止していない。

## 条件

N100000、非observer初期1人、各点1000回（早期終息含む）。ER/SF基準次数4/8、P=0〜.99・.01刻み、Phi0/.1/.3/.5、3介入、SPIR6率比。SIRはI、SPIRはPで開始。引き金I包含、自己発症時発動、Q/R後監視、隔離P/Iの進行を維持。Pは介入なし1辺感染確率、phiはobserver比率、SPIRのP状態と別物。

従来版とCM版はそれぞれ28000条件×1000=2800万試行分。新CMのSF1400万試行はすべて新規。ER1400万試行分は従来1000回版と共用し、二つの独立標本とは数えない。従来版は既存100回の280万をrun0..99として保持、run100..999の2520万を追加する。合計の新規は3920万試行。

## SFの違い

従来SFは連続Paretoの丸め、次数和の厳密調整、自己ループ/多重辺修復と中立swapを含む単純グラフ。今回のCMは離散p(k)∝k^-gammaを直接標本化し、奇数和の際のみCM.javaと同じ1次数減で偶数化、スタブ一様shuffle→pair。自己ループ・多重辺を残し、平均を後から強制調整しない。

kmax316、kmin2/4でgamma3なら期待平均3.176285/7.013977となる。比較のため期待平均4/8を優先する設定を仮定し、gamma2.6119273018983824 /2.7460489539189243へ調整。これは任意質問後に明示した仮定であり、ユーザーが選択回答したものとは記録しない。実測平均・2次モーメント・相異なる隣人数平均・LCC・ループ/平行辺数を監査し、gammaや分布と辺処理を同時に変更する比較であることを明記。

`DirectedGraph.fromEdgeListWithUndirectedFlag`に自己ループの2arcを同じ配列位置へ書き込む不具合があり、各arcの直後にcursorを増やす修正を実施。非ループの順序は同一。全JUnit通過、追加testは非zero番号loop、平行辺、100seedの次数保存。既に走る従来計算は凍結classesなので影響しない。

多重辺m本はm本の独立感染clock（合計m lambda）。自己loopは次数へ2算入するが感染不可。検知・処置は各Iイベントにつき相異なる人単位とし、平行辺で同じ相手への50%隔離試行や忠告を重複させない。自己発症は1回のみ。元単純graph上の乱数順も保持した。

## 検証と生成物

事前予想は両出力先`predictions.json`。CMは独立PythonのJava乱数/CDF/偶数化/Fisher–Yatesで全次数と全edge multisetを照合。新kernelは単純graph24000軌跡完全一致、2node60万試行で多重辺感染確率式を検査、1000試行で通知の重複排除、独立4nodeCTMC32万試行の照合、小規模N2000・420条件×100回のpilotを通過してから本計算。pilot PDFは作らない。各stage終了時に全raw・分母・seed・成分上限・率・平均/SDを検証、失敗時停止。

- 従来版: `out/initial1_r1000_legacy_20261106/`。1000回追記と中断再開を元runner直接1000回と全列照合するgateも通過。worker PID89285（起動時）。
- 新CM版: `out/initial1_r1000_cm_20261106/`。worker PID90061（起動時）。
- 起動: 承認済み`/bin/bash scripts/run-size-comparison-20261105.sh --initial1-1000` / `--initial1-cm-1000`。
- 最新は各`STATUS.json`と`PROGRESS.json`、完了は`COMPLETED.json`で確認。重複起動しない。
- CMのSF計算後、検証済みER1000を待ち、raw hashとgraph/mask hashを再確認して共用する。
- 完成予定ファイル名: 従来`SIR_SPIR_initial1_r1000_97pages_ja.pdf`、CM`SIR_SPIR_initial1_CM_r1000_97pages_ja.pdf`、追加`CM_vs_legacy_comparison_22pages_ja.pdf`。現時点で完成したとは扱わない。
- 表紙1+本文96の同じページ順・拡大図位置、Type42の日本語埋込、全97ページのnative描画・検索を検証してから完成記録を出す。比較22ページと差分CSVは別途作成。

平均の95%近似区間は固定graph/maskに条件付けた感染乱数のみ。単一graph間の変動は評価しない。立上がりの数値を無限サイズ転移点と同一視しない。曲線の滑らかさ・大小関係は強制しない。
