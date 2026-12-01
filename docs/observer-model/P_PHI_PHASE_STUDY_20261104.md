# P–φ平面でのSIR/SPIR比較（2026-11-04）

ユーザー依頼：教授の「転移点が動くのか」「横軸P・縦軸phi・色R∞」という意図を、ユーザー自身が詳しくなくても検討できるよう、流行確率・条件付き規模・初期化・サイズ・規則の感度まで含めて結果を出す。追加指示として、必ず小規模から開始し、段階ごとに検証すること。AGENTS.mdへこの継続方針を追記した。

出力は`out/phase_plane_sir_spir_20261104/`。

- `P_phi_read_this_first_ja.pdf`：10ページの読み方・代表色図・境界差・既存N100000との補助比較。
- `P_phi_SIR_SPIR_report_ja.pdf`：99ページの詳細。全ER/SF4/8・3介入・全6率比、初期人数、サイズ、旧/新規則、区間。
- `FINALIZED.json`：最終成果物と追加検証の完了記録（存在とhashを確認する）。`COMPLETED.json`は当初の段階計算の完了記録。

## 現在のモデル

検知の引き金Iも隣人介入の対象とする。observer自身は必ず隔離。モデル1は全隣人隔離、モデル2は隣人ごとに独立50%隔離、モデル3は忠告ごとに受け手の感染hazardを半減。自己発症時にも発動し、隔離・回復後も監視。健康状態と隔離は別で、隔離P/Iも進行してR∞へ入る。

SIR mu=1。SPIR lambda1:lambda2=1:1/2:1、mu1:mu2=1:1/2:1/3:1、mu1+mu2=2。無介入の1辺感染確率Pをそろえてlambdaを逆算。初期は非observerから一様、SIR I/SPIR P。一次比較は初期1人。P状態・確率P・phiを区別する。

## 段階と検証

独立4node CTMC240000試行→smoke16条件×3回→pilot N1000/1graph/各20回（2464条件49280試行）を全件検証してPDF→maps N2000/3graph/各30回（49392条件1481760試行）→初期2人の全平面423360試行→境界P=.01細分化364500試行→N1000/2000/8000・初期1人/0.1%のサイズ感度972000試行→引き金I包含/除外の388800試行。

独立graph/配置replicaを平均の単位とし、固定graph内の多数試行と区別する。observer配置は同じ無作為順列のprefix。境界の重点精査はモデル1・率比とも1:1・phi=.1/.3/.5/.7/.9であり、全6率比の無限サイズを精査したわけではない。

最終確認でsizes/rulesの一部のbracket幅が広いことが分かったため、方向に関係なく全ての広いbracketを追加測定した。最初に.05格子でbridgeし、次に.01格子へ細分化。追加316320試行。両段階とも実行前の選択規則・予想・hashを保存し全rawを検証。有限のcrossingがある全比較を.01幅以下の実測点で挟んだことを`sizes_RESOLVED.json`、`rules_RESOLVED.json`で確認した。

その追加結果は`sizes_complete_aggregate.csv`、`rules_complete_aggregate.csv`と対応する`*_complete_boundaries.csv`。初回だけの集計よりこちらを優先する。旧PDFは`report_before_gap_refinement.pdf`として保存し、最終PDFを再描画。元のproduction source manifestは保持し、追加の選択コード・描画ソースを別snapshotへ保存した。

observerなしで両engineを比較する別対照240組（480実行）では、生人数・時刻・初期nodeまで一致した。Gradle71件・新解析単体テスト7件成功（追加bracket選択と打切り処理も確認）。主計算とCTMC/smoke/controlを混ぜない。sizes/refine/rulesの一部は同じseedの再計測で、独立標本数として合算しない。

## 指標と結果の読み方

平均R∞、Pr(R∞>=5%)、E[R∞|R∞>=5%]を別の色図にする。条件付き該当0回は未定義。境界の主定義は平均R∞=1%とPr(R∞>=5%)=10%。平均0.5%/5%、大流行1%/10%の感度もCSVへ保存。最初の上向きcrossingを採用、再交差も記録。補間値は実測点とは別。未到達を0や1へ置換しない。

N2000、初期1人、モデル1、率比とも1:1、phi=.1では4種類のnetworkすべてで、SPIRの操作的な境界がSIRより低かった。両定義のpaired階層bootstrap300回の点ごとの95%区間は負側。例：ER4の平均1% crossingはSIR .437200、SPIR .350829、差-.086371、区間[-.120633,-.081079]。これは3graphによる探索的な有限Nの区間で、無限サイズの臨界点の区間ではない。

重点精査の残る32比較（4network×phi=.3/.5/.7/.9×2定義）では、SPIRは基準へ到達したがSIRはP<=.99で未到達。数値の差やbootstrap区間を無理に出していない。これは「差なし」という結果ではない。一方、未到達だけからSIRの真の転移点を1以上と断定してもいけない。

phi=.1の初期1人ではN1000/2000/8000でも境界差の方向が残るが、サイズ・初期化・SF cutoffへの依存がある。真の無限サイズの転移点移動の証明とはしない。旧規則との比較でも境界が変わるため、引き金I包含/除外を混同しない。

既存のN100000・初期100人・100回平均（各network1graph）の3200条件・32万試行も、source/graph/raw hashと人数・換算を再検証して補助比較に使用。初期人口比0.1%の比較であり、初期1人/3graphの精査へ混ぜない。追加の大規模感染計算はしていない。

再実行・解析入口：`notebooks/phase_plane_study.py`、`PhasePlaneStudy.java`、`phase_plane_report.py`、追加bracket精査`refine_phase_plane_gaps.py`、短い説明版`create_phase_plane_summary.py`、既存大規模参照`reuse_phase_plane_large_reference.py`。各段階の予想・計画・raw・checksum・VERIFIEDを保持している。
