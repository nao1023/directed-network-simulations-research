# 研究経緯と再開時の前提

## 2026-11-14：1万ノードPDF改訂版（20graph・各P計10万回）完成

ユーザーは2サイズPDFの指数/P*差の原因説明を踏まえ、新しい高精度N10000PDFを依頼。新dataset `out/ER4_N10000_corrected_CCDF_20261114/`。Φ0〜.40を.05刻み、予測Pc近傍の実測5P（Φ.25は7P）全47条件。stage2既存16graph×5000=8万回/Pに、独立graph key200..203・analysisRep16..19各5000回を追加し20graph×5000=10万回/P。新規94万、再利用376万、近臨界計470万。全small/limited pilot・graph/seed/raw gate通過。感染kernel・rates・初期1・監視隔離規則は既存と同じ、元データ/PDFは保持。

旧1024以上100試行などのP候補ゲートは使わず、独立導出のPを全て残した。N640000の同じP・人数Sとtail比を比較し、2点連続10%抑制を操作的cutoff境界として窓を選ぶ（a=.5への近さ/適合pでは選ばない）。全事前窓[8,32]/[16,64]/[32,128]/[64,256]・全P感度、20graph/16reference独立1000bootstrap、窓再選択頻度と幅、中心化bootstrap適合検査。新しい1万有効aは主に.53前後だが大半の主窓は単一冪則不適合、真の臨界指数確定とはしない。例Φ.3中心P=.523239、主S16–64 a=.530、64万同窓a=.508、窓再選択幅.516–.544、p=.008。正しいPでのcutoff/微視域の影響が残ることを明示。

最終PDF `ER4_N10000_corrected_CCDF_and_effective_slopes_ja.pdf` 18p（近臨界overview、各ΦのPi/√sPi/局所傾き、cutoff根拠、まとめ、窓/P感度、説明、旧固定graph101本×8Φの参考付録）。全raw sourceSHA・hist/mean恒等式・18nativeページ/contactと詳細目視済み。COMPLETED/AUDIT/PDF_VERIFIED参照。見つけやすいrootコピー **`ER4_1万ノード_改訂版_20261114.pdf`**。元PDFは変更していない。再開する必要がある場合はproduce.pyを直接再実行してfrozen_grid timestampを変えず、resume.pyラッパーを使う（既存完了runを再計算する指示はない）。

## 2026-11-13 最終完了：ER4転移点研究・旧2サイズ10万回とも完了

転移点研究の最終成果は `out/ER4_transition_FSS_refinement_20261113/ER4_transition_predictions_derivation_scaling_ja.pdf` **28ページ**。`FINAL_COMPLETED.json`、`FINAL_AUDIT.json`（全raw/SHA/seed/graph/plan・28nativeページ・contact/詳細目視済み）、`transition_results_with_lambda.csv` を確認する。旧3P/5P/広域二次FSSは履歴で、最終表は `profile_transition_summary_final.csv`。初期1・ER4・等率SPIR。全Phi0〜.40を.05刻み、4N(1万/4万/16万/64万)、追加16独立graph/N・各P5000回。最終5P、Phi.25のみ区間clip解消で7P。有限ER本計算総数**19936000**（4896000+8640000+5760000+640000、pilot/木上検証は別）。全9Phiの最終局所FSS基準通過、左右endpoint率<.02。根のstatCIとサイズ/次数系統差は別。

解析：AA再生ブロックでR=mA EW=1、可算CTMCの-QV=rによりR=pi0^T(-Q)^-1r。Phi0厳密Pc=.25、smallPhi Pc=.25+.73950961367456Phi+O(Phi²)。一般Phiは導出式の期待値の数値解（初等関数閉形式ではない）。二次モーメント有限上側過程から局所木上alpha=.5を導出。**有限ERの熱力学極限・全P単調性の厳密証明は主張しない**。全モーメントの有限N有効alphaが高Phiで.47前後、局所CDF傾きは中間Sで.5付近という差もPDFに明記、Pずれのみの説明で済ませない。数値FSS PcのPhi.4≈.620007と木上根≈.618924の差≈.0011、近似次数/最小N感度も表で示す。

別の旧long `out/ER4_two_sizes_r100000_CCDF_20261113/` はdisk guard停止から同設定・seed・saved chunksで再開し**23:47全1616条件/161600000 outcomes完了**。N1万と10万それぞれ808条件・各100000回、COMPLETED/N別COMPLETED全raw検証済み。10万PDF `N100000/ER4_N100000_r100000_CCDF_and_slopes_ja.pdf`（12p、SHA bd5026328bfd57bbffba0fb7668cb065de215e08e969592884b92f268e14997f）。元Swift sidecarのruns1000は継承メタデータ誤記でraw/PDF本文は10万回正しい。`post_validation/verify_r100000.swift` を独立に実行し各Nの別 `_native_r100000_audit` で全12p/各100000回を再確認、元結果は変更していない。

予測/説明/不一致/未解決点まで最終PDFでレビュー済み。キャンセル済みinitial100 legacy/CM研究は再起動していない。以後、新しい研究指示がなければ完了済みworkerを重複起動しない。

## 2026-11-13：N10000の√s補償PDF

ユーザー依頼で完成済みER4 N10000・初期1・各P100000回（808条件）の縦軸をsqrt(s) Pi(s)に変換。`out/ER4_N10000_r100000_sqrtPi_20261113/ER4_N10000_r100000_sqrtPi_ja.pdf` 全12ページ。全101曲線/phi、元のP*とフィットを代数変換（傾き0.5−a）、phi.35/.40は適格候補なし。元データ・PDFのSHA不変、追加シミュレーションなし、全ページnative検証済み。元N100000実行設定に変更なし。

**2026-11-13 14:07復帰時確認：ER追加2件とも完成済み**。ER4広域Fig2(b)は05:28に1736条件/1736000試行分、15ページ `out/ER4_phi005to040_wide_CCDF_20261113/ER4_phi005to040_wide_Pi_Fig2b_ja.pdf` 完成。phi.05〜.40の8種類、各201P・刻み.001、Piに乗算なし。ER6/8/10 SIR/SPIRは08:40に2472条件/2472000試行分、12ページ `out/ER6_ER8_ER10_SIR_SPIR_20261113/ER6_ER8_ER10_SIR_SPIR_P_Rinf_ja.pdf` 完成。phi.20/.25/.30/.35、P.00〜.99＋.995/.997/.999。双方N100000・初期1・各1000回、全raw/全nativeページ確認済み。完成PDFのSHA再確認と代表図目視を実施、復帰後に重複起動していない。実測ER平均次数6.01826/8.02024/9.98858。共通検証gateはN2000・256条件pilot、3200 paired軌跡、独立CTMC240000、追記/再開一致。

## 2026-11-13 13時頃：ER4・2サイズ・各P100000回CCDF本計算

依頼はER4の旧wide Fig2b（phi.05〜.40の8種類）をN10000/N100000、初期1、各P100000回で再作成し、曲線数を約半分、候補Pc近傍の傾きも推定、準備後ETAを示すこと。別dataset `out/ER4_two_sizes_r100000_CCDF_20261113/`。旧範囲を維持しP.002刻み各101本、808条件/size、計1616条件/161600000試行。N100000は同じgraph/mask/seed/rateでoldwide1000 prefixを各条件保持し99000追加。N10000は全100000新規。新規160792000、再利用808000を二重計上しない。

モデルはSPIR等率mu1=mu2=1、lambda1=lambda2=(1-P)^(-1/2)-1、非observer初期1、引き金I包含全隔離・Q/R監視継続。N100000graph/mask完全再利用、N10000新ER G(N,4/(N-1))を監査。各phi/Nを段階検証。5000行atomicチャンク→最終rawへ一度統合、全件seed/会計/component再検証後に重複一時チャンクだけ削除。raw/最終検証/整数histを保存し旧成果は変更しない。

GATES通過：独立CTMC24万、元核1600paired軌跡、全8phi smallpilot、100→1000追記、137行からの実チャンク再開、壊れた.tmp無視、実際の100000行ゼロ率control保存再読、2サイズ各40P×300速度trial、N100000追加4P×1000の原raw完全一致。初期ETAは3threadで約96.6h（N1万7.5h、N10万89.1h）だったが、1000-run検証では300-run測定より実効速度が約5〜6倍速く、初期未定常計測の影響を注記。ETAは暫定保守値で実進捗から再評価する。

ユーザーが短縮検討を依頼。並列/チャンク計10設定で全結果一致を確認し、同じ101本を臨界域へ重点配置する案の計算量約.31倍を計算したが、その後ユーザーが明示「短縮しなくていいや、そのまま進めて」。したがって重点配置案や並列変更は採用せず、元の等間隔.002・3thread・R100000のまま本計算を起動（launcher PID42798）。重複起動しない。まずSTATUS/PROGRESS/ERROR/各phi_VERIFIEDを読む。N10000全phi→N100000全phiの順。初期ETAを確定的4日完了と誤案内しない。

各phi/Nの傾きはnested-tail共分散GLSと1000bootstrap、P選択再実施、人数窓感度を記録。有効累積指数alphaをbetaと区別し、a=.5へ合わせない。大Rで単一べき則不十分ならそのまま報告。各NのPDFとphi別PNG/SVG、最後に2サイズ比較を自動生成・native全ページ検証後にCOMPLETED。空き容量5GiB未満なら当該workerが停止・チャンク保持、旧結果を削除しない。


## 2026-11-13 09:57：ER10・初期1人・同じlambda比較を開始

ユーザー依頼「ER平均次数10、phi0〜.30を.05刻み、SIR/SPIR、ほかさっきと同じ」。初回応答で初期100を引き継いだが、直後にユーザーが「初期1人」と訂正したため初期1を採用。N100000、各1000回、lambda(SIR)=lambda1=lambda2、mu=mu1=mu2=1、モデル1。直前lambda図と同じ100点lambda_j=(1-j/100)^(-1/2)-1（j0..99、非等間隔0..9）。7phi×2model×100lambda=1400条件、140万試行。これは同じP比較ではないと明示。新出力 `out/ER10_initial1_lambda_phi000to030_20261113/`。

保存ER10graph/maskを元network_provenance hashと照合して再利用、outcomesは再利用せず初期100も混ぜない。実測平均9.98858、単純、巨大成分.99994。source/plan/predictions/classes/graph/mask凍結。独立4node CTMC24万、directlambda2node厳密確率50万、旧simple核と3500paired軌跡・最終状態、N2000全7phi/両model5lambda各100回（70条件）、100→1000追記と137→1000途中再開完全一致が通過。GATES_VERIFIED.json参照。

09:57にcaffeinate経由で本worker起動（launcher PID36614）。kernel変更なし。各phi検証後に通常/拡大PNG/SVGを保存し、最終は4pPDF（全域、拡大、logR、モデル別重ね合わせ）をnative検証してCOMPLETED。まずSTATUS/PROGRESS/ERRORを確認し、重複起動しない。元のfirst10/4サイズworkerには変更を加えていない。


## 2026-11-13：SPIR近似母関数・凸の検証と初期100人lambda図

ユーザーの再依頼を受け、source-starのPoisson母関数を新規導出。詳細 `out/ER4_PGF_FSS_20261113/DERIVATION.md`、5pPDF。局所式は独立CTMC216例と誤差2.64e-14未満で一致。世代間の親族時計をリセットする点は近似。履歴0/1/2の3近似を保持。親・祖父母時計の履歴2で近似Pcはphi .05/.1/.15/.2/.25/.3/.35/.4に .28845/.32993/.37397/.41983/.46646/.51249/.55642/.59689。実測CCDF候補とのずれが大phiで残り、元モデルの厳密解としない。射影Hessian係数B>0、近似内でCCDF指数1/2・流行発生確率beta_q1。大流行規模betaは未導出。新規感染simulation0。

既存の初期1人N10/20/40/80万のモーメントcutoffを使った交差推定を試したが、境界依存/広いbootstrap/微分scaling診断不通過につきPc/指数値は不採用（FSS_VALIDATION.json）。成功するまで範囲を選び直していない。

初期100人の凸の違いをraw再検証：P.6/.7/.8、phi.05の平均R .687401/.760995/.816260、phi.3 .078598/.164088/.259962。両phiで全1000回R>=.01なので、同区間の主因を発生率qの違いとはしない。同じ3点のP軸の傾きはphi.3で .8549→.9587だが、lambda軸では .3495→.2337。座標換算で曲率の符号が逆転する具体例。滑らかな非退化変換ではPc付近の真のbetaは不変。全曲線の因果機構・指数不変の証明とは区別。

追加依頼「初期100人ER4 SPIR phi.05/.1/.2/.3、横lambda縦R、グラフ出して」に対し、同条件の完成400条件×1000回を全raw hash/平均/SD/率一致再検証し、実際のlambda1=lambda2を横軸にして再描画。別folder `out/ER4_initial100_lambda_Rinf_20261113/`、1pPDF/PNG/SVGとCSV。N100000、mu1=mu2=1、モデル1、非observer初期100、全lambda0..9と拡大0..1.5。元P.01刻み由来の非等間隔lambda、追加の独立試行は0。COMPLETED.json参照。


## 2026-11-13：ER4累積分布の指数・母関数検証

ユーザーから「phiでPcは動くようだが傾き/臨界指数が変わるか、configurationModel.pdfの解析で検証」と依頼。`out/ER4_exponent_diagnostics_20261113/REPORT.md` と4p `ER4_exponent_diagnostics_ja.pdf` に結果保存。新規感染simulation0。既存raw316ファイルの元VERIFIED hash/行/収支を再検算。累積点のnested-tail共分散を使ったGLS、試行bootstrap、P/人数窓感度を確認。

直線性候補P*はphi.05から.40で .293/.331/.378/.432/.484/.541/.583/.632。これはPcの確定値ではない。S16–1024の有効累積指数aは .451/.469/.539/.415/.470/.426/.561/.442。単調phi依存なし。ただしphi.20/.30の固定候補のbootstrap区間は.5を含まず、その差は保持。P選択/finiteN/graph誤差を含まないので、変化・不変の双方とも未証明。条件付き人数密度の直線性とCCDF直線性が一致しない（範囲外の肩の寄与）ことも記録。方法の追加は探索的と明示。

PDFのH=xF(H)展開から、F'(1)=1かつ有限非零F''ならpmfS^-3/2・CCDFS^-1/2、生存率一次を導出。SIR現規則ERではkappa=z(1-phi)exp(-zphi)、Pc=1/kappaが媒介node集合から導出可能。回復時間共有PGFの積分を96/128点で照合し一次係数を数値検算。SPIR全体の厳密な履歴依存cavity/次世代方程式は未完成で、PDF静的G1へP代入で解決済みとはしていない。3node observer鎖の厳密二歩確率はlambda/(lambda+1)*lambda/(lambda+2)、単純二乗と区別。

別の進捗質問に対してER追加2件の完了を確認：ER4 wideは05:28、ER6/8/10 P-Rinfは08:40に2472/2472、12pPDF完成。既存worker/研究データの変更なし。


## 2026-11-13：configurationModel.pdfを読書

ユーザー指定Downloads/configurationModel.pdf（Configuration Model Revisited、Hasegawa/Iwase/Igarashi/Obata、2018-10-14、全14p）を全本文抽出・全ページrenderし、図と主要数式を確認。[読書記録](observer-model/CONFIGURATION_MODEL_READING_20261113.md)。Molloy–Reed、G0/G1、最大/第二最大成分、psi、tau、有限サイズscalingと観測量を整理。

特にPDF Fig9は成分個数の累積sum n_a、現行piは初期1人の感染規模の上側累積。静的に頂点一様なら重みaが入り、tau5/2で前者傾き-3/2・後者-1/2。現行は非observer初期・連続時間伝播相関・動的隔離のため静的対応も自明ではない。PDFのgamma_c3.47875（kmin1/無限cutoff・元graph成分転移）を、新SFkmin2/kmax316/gamma2.5の感染Pcに使わない。PDFの内部不整合らしきEq7/15/29/57/60と差分式の注意を読書記録に分離し、無検証で式を実装へコピーしない。新規simulation開始/既存worker変更なし。


## 2026-11-13 04:23 JST：ER追加2件の承認待ちを解消し、本計算開始

元threadがwaitingOnApprovalで止まり、ER用scriptは実行されていなかった。「準備段階」という以前の報告は不十分だった。現threadで `bash scripts/run-er-followups-20261113.sh` のサンドボックス外実行承認を取得し実行。Gradle test offline成功（既存task up-to-date）、全graph/mask監査、独立4nodeCTMC24万試行、N2000 pilot256条件各100回、追記/再開完全一致が通過。実測平均次数ER4=4.00076、ER6=6.01826、ER8=8.02024、ER10=9.98858。単純性/巨大成分等はgraphs/N100000/network_audit.csv。

04:23にER4広範囲CCDF（wide PID25600）とER6/8/10のP-Rinf比較（sweep PID25601）の本計算開始。04:23:34時点wideはcoarse168条件のうち94条件（再利用込み）、sweepは81/2472条件のraw1000回が揃った。段階検証完了とは区別。両出力先STATUS=production、ERRORなし。各PROGRESSは変化するので再読する。

元threadへ二重起動不要を通知済み。6400 paired軌跡一致をログで確認したが、元GATES/レビューに3200との過少カウント誤記があったため validation_count_clarification.json に式とログ根拠を別記。固定source/manifestを改変していない。


## 2026-11-13 04:13 JST：新SF gamma2.5の追加依頼・本計算起動

ユーザーが新SF、phi=.25/.275/.30、SIR/SPIR、横P・縦平均Rinf、最低次数2・冪指数2.5、ほか以前同様を明示。N100000、初期非observer1人、各1000回、モデル1・等率、kmax316を採用。P0.. .99を.01刻み＋.995/.997/.999、618条件。別データセット `out/SF_gamma25_phi025_030_20261113/`。旧SF4結果や既存gamma2.6119を混ぜない。

新graphは実測平均4.39984、最小2/最大316、巨大成分1.0、自己loop11・平行辺超過116。自己loop/平行辺を保持。最低次数2厳守のため、奇数和なら全次数列を再抽選（偶数和条件付きiid、今回本graphは1回で偶数）。独立Pythonで全次数列・stubペア一致を確認。

事前PLAN/CODE_REVIEW/predictions保存、ソース/クラス/graph/mask/計画hash固定。4node multigraph独立CTMC32万試行、2node平行辺60万試行・bookkeeping、N2000全3phi/両model/4P各100回、100→1000追記と137→1000再開の完全一致が通過。GATES_VERIFIED.json参照。pilot PDFなし。新workerは1thread、各phi全raw検証後に次へ、失敗時停止。固定graph/maskの全試行平均でありPc/beta確定ではない。完成時5ページPDFを自動生成・全ページnative描画/文字検証。

初回launcherはvenvのsymlink解決で依存importが失敗し、感染実験前に終了。venv pathを保持して修正再起動。最新launcher.pid/worker.pidとSTATUS/PROGRESSを先に確認し、重複起動しない。ER2件は元threadが作業を継続していることを確認して競合編集を避けた。


## 2026-11-13 04:04 JST：自動更新後の会話復元

元thread `01a177c4-e0e0-77d2-9131-089926d944cd` のthread_historyからユーザー発言75件と直近のassistant回答を読み、既存研究記録・準備ファイルと照合した。今回の復元はモデル学習ではなく、保存履歴を作業文脈として引き継ぐもの。

直近の未完了依頼は次の2本。既存の完了した補償CCDFとは別研究である。

1. ER4、N100000、初期非observer1人、各P1000回、phi=.05/.10/.15/.20/.25/.30/.35/.40。SPIRモデル1・等率・引き金I包含。横s=S/N、縦Pi(s)=Pr(Rinf>=s)、sqrt(s)を掛けない。Pを.001刻みのカラーマップで表示。広い表示範囲は粗走査から選ぶようユーザーが委任。計画 `out/ER4_phi005to040_wide_CCDF_20261113/PLAN.md`。
2. ER平均次数6/8/10、phi=.20/.25/.30/.35、横P・縦平均RinfのSIR/SPIR比較。直前の応答でN100000・初期1人・各1000回・モデル1を引き継ぐと明記。P=0.. .99を.01刻み＋.995/.997/.999、全2472条件。準備先 `out/ER_followup_20261113/`。

04:03確認では両新出力先はJava source・予想・検証用コード等の準備段階で、STATUS/PROGRESS/完成マーカーなし。本計算やpilot完了を意味しない。起動前にコード精査、独立小系照合、graph監査、限定pilotと段階検証が必要。コードのデフォルトoutは旧研究を指すので、実行時は新しいoutを必ず明示する。

既存workerは保存進捗が増加し継続している：first10は2459/2800条件（各10000回、部分条件8600回）、従来4サイズFig2(b)は6223/6400条件（各1000回）。条件の生成完了と段階VERIFIEDを区別する。重複起動しない。初期100人旧/新97ページ比較の意図的STOPは維持。臨界指数専用723条件と新CM補償CCDF612条件は既存記録上完成、指数変化確定とは扱わない。

自動更新ログでは03:59:53に0.167.2への更新・終了要求、04:00:53に60秒猶予後の強制終了、04:00:54に新server準備完了。感染simulationの不具合が今回のCodex切断原因と判明したわけではない。復元作業では研究workerの起動・停止・結果変更なし。


**2026-11-13 03:34 JST進捗確認**：臨界指数専用は11/11 01:53に全723条件/723000試行と12ページPDFが完成。`out/critical_exponents_initial100_legacy_20261110/critical_exponent_final_ja.pdf`のhashと全12native描画記録を再確認。β変化の確定ではなく、適格点不足や窓/境界不安定の条件も残る。新CM細密CCDF16ページは完成済み。先頭10ページ10000回版は2450/2800条件（87.5%）、ER4/新SF4/ER8各700条件検証済み、最終新SF8を計算中。従来4サイズFig2(b)は6215/6400条件（97.1%）、最終N800000・初期100のfineを計算中。両Java稼働を確認、稼働中ERRORなし。明示停止した初期100の旧/新97ページ2workerは停止維持。新規simulationやworker再起動は行っていない。

**2026-11-10 18:37：新CM/ERの細密補償CCDFが完成**。`out/initial1_newCM_denseP_and_first10_20261110/dense/compensated_CCDF_final_ja.pdf`、16ページ。初期1人・N100000・各1000回・612条件/612000試行分、P.001＋候補周辺.0002。全raw/CCDF/全nativeページ検証済み。先頭10ページPDFのみ10000回へ追加中（first10/）、未完成。真のPcは断定していない。

**2026-11-10最新の変更：初期100の旧/新97ページ比較2本をユーザー指示で停止。新規SFは新CMを採用**。[新計画・回数訂正・起動記録](observer-model/NEW_CM_DENSE_CCDF_AND_FIRST10_20261110.md)。新出力`out/initial1_newCM_denseP_and_first10_20261110/`。**denseは初期1人・N100000・各1000回**、ER4/新CM SF4・phi.05/.1/.2/.3・横s縦sqrt(s)Pi・ER赤〜黒の範囲を.001刻み、候補周辺.0002。ER204条件は検証済み9ページ先行PDFあり。**10000回にするのはfirst10 PDFのみ**：元97ページのviewer1〜10（ER4/SF4/ER8/SF8、phi0、SIR/SPIR6率比）、2800条件・2800万試行分。初期100 outcomesは使わない。両workerはgate通過後起動、dense PID75243（表示修正後再開）、first10 PID74633。各STATUS/PROGRESSを確認し重複起動しない。臨界指数専用は初期100・旧SFのまま継続、既存Fig2(b)も変更なし。停止した97ページ2本を再開しない。

**2026-11-10：初期1人・新CM版・各1000回の先頭10ページPDFを作成**。ユーザー指定「100回ではなく1000回、最初の10ページだけ」。完成済み97ページ版のhashと1000回条件を再確認し、表紙を含むviewerページ1〜10を抜粋。`out/initial1_cm_r1000_first10_20261110/SIR_SPIR_initial1_CM_r1000_first10pages_ja.pdf`。全10ページnative描画、日本語抽出、各ページ全テキストの元PDFとの一致を確認。追加感染simulationなし。既存worker変更なし。

**2026-11-10追加依頼：初期100人・旧SFで臨界指数の専用計画を立て実行**。[計画・条件・起動記録](observer-model/CRITICAL_EXPONENT_INITIAL100_LEGACY_20261110.md)。ER4/旧SF4、phi.05/.1/.2/.3、SPIRモデル1・等率、N10/40/80万、各1000回。既存データでPを絞り、未知Pc/betaのprofile・cutoff/初期床/N依存・独立3graph・bootstrapを確認。100-seed CCDFを単一seed tauへ換算しない。最大723条件/723000試行分（再利用込み）。新出力`out/critical_exponents_initial100_legacy_20261110/`、PID69547。15:21 JSTに小規模gate通過、基準用SIRの本計算へ移行。既存3workerは変更・停止していない。先にSTATUS/PROGRESS/ERRORを確認し、重複起動しない。指数値はまだ未確定。

**2026-11-10：Fig.2(b)の目的・分かること・限界・今後の検証を説明する14ページPDFが完成**。[資料と検証記録](observer-model/FIG2B_EXPLANATION_PDF_20261110.md)。既存の検証済みN100000・336条件/336000試行から実測図を掲載し、模式図と区別。4phi比較は実施済みだが指数変化の数値判定は未実施。新規感染simulation・指数fitなし。全14ページnative描画・日本語抽出・目視確認済み。進行中workerは変更していない。

**2026-11-10追加依頼：新旧SF比較を初期100人で再実行**。[条件と新worker](observer-model/INITIAL100_SF_COMPARISON_20261110.md)。ユーザー明示。完成した初期1人版と同じN100000・1000回・全率比/介入/phi/Pで初期だけ100へ変更し、同じ旧/新graphを再利用。旧100人100回の280万prefixと一致するFig2(b)検証済みstageを再利用し、新CM SF1400万を新規、ER1400万を共有。出力`out/initial100_r1000_legacy_20261110/`と`out/initial100_r1000_cm_20261110/`、12:47 JSTに起動しgate検証中。旧版63519/新CM63520（起動時）。先にSTATUS/PROGRESSを確認し重複起動しない。97/97/22ページは全検証後に自動作成。4サイズFig2(b)workerは変更・停止していない。

**2026-11-10 11:09確認：新旧SFの1000回版と比較PDFが完成**。[条件・完成記録](observer-model/INITIAL1_R1000_CM_COMPARISON_20261106.md)。旧版04:10、新CM版04:11にCOMPLETED。各97ページと新旧重ね合わせ22ページが存在し、checksum/ページ数を再確認。97ページ版は全native描画・日本語抽出も確認済み。各2800万試行分のraw検証済み、ER1400万は共有なので2標本と数えない。現在Fig2(b)4phi・両初期人数は1196/6400条件（約19%）で進行中。7つのN/初期人数群のcoarse168条件ずつは検証済み、80万・初期100人のcoarseを計算中。重複起動しない。

**2026-11-09追加依頼：phi.05/.1/.2/.3のFig2(b)を初期1人・100人の両方で作る**。[条件と起動記録](observer-model/FOUR_PHI_FIG2B_DUAL_SEED_20261109.md)。ユーザーが両初期人数を明示。両方1000回、元のER/従来SF4・N10/20/40/80万を維持。6400条件・640万試行分、43万5600再利用・596万4400新規。出力`out/phi_four_fig2b_dual_seed_20261109/`、worker起動済み。まずSTATUS/PROGRESSを確認し重複起動しない。全検証後25ページPDFと24図を自動作成。UIのTrusted Access表示については公式のfeedback/support/機関申請を説明済みで、ここから解除不可。既存workerは停止していない。

**2026-11-09追加：教授の方針は「まず感染規模の累積分布」**。[定義・実図・次の順序](observer-model/OUTBREAK_CCDF_FIRST_20261109.md)。Pcが曖昧な段階でbetaを直接fitするより、Watanabe Fig.2(b)と同じ全試行上側累積Pi(s)=Pr(R>=s)を優先。ER基準の傾き-1/2はtau5/2に対応し、betaそのものではない。検証済みcoarse1000回からER4・初期1人の168条件/168000既存試行を再集計し3PNG保存、新規感染simulation0。全1000回版の完成とは区別し、指数変化は未判定。各phiでP細分とN依存確認を先に行う。

**2026-11-09：ユーザー指定のWatanabe–Hasegawaマスク同類結合論文を学習**。[読書記録と独立検算](observer-model/WATANABE_HASEGAWA_MASK_2022_READING_20261109.md)。Physica A603(2022)127760、公開v2本文を確認。二型の前向き/後向き母関数を分け、代表条件Tc=.4114159559を決定論的に再現。qと条件付き規模と平均を区別する理論が参考になる。observer隔離には時間履歴を追加する必要があり、論文の静的タイプ別感染確率を現行SPIRへそのまま適用しない。新しい感染simulationは開始せず、既存workerは変更していない。

**2026-11-07：教授の「phi増大による臨界指数変化」仮説の説明と検証計画**。[手計算・重要な平均の区別・計画](observer-model/CRITICAL_EXPONENT_INTERPRETATION_20261107.md)。beta変化は未確認。初期1人の全試行平均は大流行確率qと条件付き規模rの積を含み、両方1次でも平均は2次。observerなしER4の標準Markov SIRでq≈5epsilon,r≈8epsilon,平均≈40epsilon²を手計算し説明図を作成。二歩P²だけではPc>0で指数は変わらない。現行ルールの3node chainの二歩成功確率も厳密CTMCで照合。追加の大規模simulationは開始せず、稼働中3workerは変更していない。

**2026-11-06追加依頼：初期1人・各1000回の97ページ版＋離散べき則CMのSF版を計算中**。[条件・検証・進捗先](observer-model/INITIAL1_R1000_CM_COMPARISON_20261106.md)。従来SFは保存100回へ900回を追加。新CMは自己loop/平行辺を保持し、期待平均4/8を優先してgammaを調整する仮定を明示。実測次数を強制調整しない。各2800万試行分、ER1400万を共用。出力`out/initial1_r1000_legacy_20261106/` / `out/initial1_r1000_cm_20261106/`。両worker起動済み、まずSTATUS/PROGRESSを確認し重複起動しない。最終PDFは全件検証後。以前の完成100回PDFとは区別。

**2026-11-06 03:42：初期1人で97ページ版を再現・完成**。[記録と完成PDF](observer-model/INITIAL1_FIXED97_20261106.md)。元の初期100人版と同じN100000・各100回・全6率比・3介入・ページ順を保ち、初期人数だけ1人に変更。計算済みの280万試行分を全raw再確認して使用し、新しい感染simulationは起動していない。97ページ・全ページ描画・日本語検索を確認済み。

**2026-11-06 03:03：4サイズ（10万/20万/40万/80万）×4Φ（.05/.1/.2/.3）の比較は全条件完了**。[完成記録・PDF・図](observer-model/SIZE_PHI_GRID_20261105.md)。全3200条件・32万試行分を検証し、5ページPDFを保存。別の100万/1000万を含むΦ=.1比較は03:09時点362/600点で進行中。以下の11月5日の起動状況は時点記録として読み、最新STATUSを優先する。

**2026-11-05の追加依頼：ER/SF平均次数4・SPIRモデル1、N10万/20万/40万/80万、Φ=.05/.1/.2/.3**。[条件・実行記録](observer-model/SIZE_PHI_GRID_20261105.md)、出力`out/size_phi_grid_20261105/`。初期100人・各100回・等率・P=.01刻み。32曲線、32万試行分（6万再利用、26万新規）。前の100万/1000万を含む計算は継続。追加ワーカー起動済み、STATUS/PLOT_STATUSを確認し、重複起動しない。

**2026-11-05の進行中依頼：ER/SF平均次数4・SPIRモデル1・Φ=.1でN10万/100万/1000万を比較**。[条件と起動状況](observer-model/SIZE_SCALING_PHI01_20261105.md)、出力`out/size_comparison_phi01_20261105/`。長時間ワーカー起動は承認済みで、同じプロセス内の検証・全計算・作図は追加yes不要。初期100人固定・各100回・等率・P=.01刻み。まずSTATUS/PLOT_STATUSを確認し、重複起動や小規模結果への置換をしない。

**ユーザーの訂正と進行中の本計算（2026-11-04夜）**：[P_PHI_ORIGINAL_SCALE_20261104.md](observer-model/P_PHI_ORIGINAL_SCALE_20261104.md)。スモールスタートは検証であり、小規模PDFは不要。元と同じN100000・初期100人・各100回でP–phi本計算を開始した。新出力先`out/phase_plane_original_n100000_20261104/STATUS.json`を最優先で確認する。完了・全件検証後、以前の相図PDF2つを同じパスへ自動上書きする。先のN2000相図の完了を、今回の本計算の完了と混同しない。

高Pの傾き増大の追加研究（2026-11-04夜）：[HIGH_P_ACCELERATION_20261104.md](observer-model/HIGH_P_ACCELERATION_20261104.md)。有限graphの平方根漸近を導出し、主計算・追加追跡171300試行と独立小系120万試行で検証。24ページPDFと証明全文の参照先を記録。直近の理論的結論は末尾18節も参照する。

P–phi相図の実行結果（2026-11-04夜）の追記：[P_PHI_PHASE_STUDY_20261104.md](observer-model/P_PHI_PHASE_STUDY_20261104.md)。99ページ詳細版・10ページ説明版、境界bracketの追加精査、実測値と結論の範囲はこちらを参照。成果物の最終完了は`out/phase_plane_sir_spir_20261104/FINALIZED.json`で確認する。

最新の引き継ぎ更新: **2026-11-04 19:55 JST**。現在地は末尾の**15〜17節**を先に読む。11〜14節は同日それ以前の確認記録を含む。現在の比較は「検知の引き金Iも隣人介入対象に含める」版であり、旧版の「引き金Iを除外」と混同しない。全隔離・50%隔離・忠告の作用はそれぞれ維持する。

- **完了**: 引き金I包含版、N100000・初期100人・100回平均、28000条件・280万試行。元PDF viewer 1〜97ページに対応する97ページPDFも完成。
- **完了**: 別graph/seedの縮小版、N2000・初期2人・20回平均、28000条件・56万試行。97ページPDF完成。初期人口比0.1%を保つ比較であり、初期100人の比較ではない。
- **進行中**: 同じ引き金I包含版のN100000・初期1人。19:54:55のSTATUSでは6594/28000条件。旧モデルの全4段階完了とは区別する。
- **新しい研究段階**: P–phi相図。N1000・1graph/種類・20回のpilotは2464条件・49280試行を検証済み、76ページのpilot PDFあり。N2000・3graph/種類・30回のmapsは49392条件の試行生成後、raw検証中。最終相図・立上がり精査・サイズ/規則感度の完了とは扱わない。

この復習で新しい感染simulationは起動していない。更新中のworker・既存source・結果には変更を加えず、完成CSVの整合性、保存された検証記録、PDFのページ数とchecksumを確認した。確認範囲と時点情報は`out/research_review_20261104/review_snapshot.json`に保存。

復習日: 2026-10-26（日本時間）。この会話、ローカルのGit履歴、README、発表台本、論文TeX、実装、設定、集計CSVに基づく。削除されたエディタ内の会話そのものを復元した記録ではない。日付が確認できない未コミット実験の順序は、資料・条件変更から再構成した段階順であり、厳密な実施日時を意味しない。

今後の作業再開時は、まず本書と、対象データセットのREADME・CSV列・実行クラスを読む。モデルの新規変更は今回行っていない。本書作成中には新しいシミュレーションを開始していない。

## 1. 研究の全体像

研究基盤は「有向ネットワーク上の閾値付き行動採用SARを、モンテカルロとEBCMで比較する」ものだった。その後、Takaguchi・Hasegawa・Yoshida（2014）のobserverによる感染抑制を再現・検証し、発症前感染を持つSPIR、observerの配置、感染力を統制した比較へ拡張している。

週次発表では「発症前感染によってobserver戦略がいつ破綻するか」が新規性候補として挙げられ、統合発表では「限られた情報と予算下でobserverをどこに置くか」まで扱っている。最近の保存結果とこの会話では、PをそろえたSIR/SPIR、μ₁・μ₂配分、observer自身の感染可能性が中心になっている。これらは研究の異なる段階であり、古い発表のテーマだけを現在の唯一の目的とは決めつけない。

## 2. 記号とモデルで取り違えてはいけないこと

| 記号・状態 | 意味 |
|---|---|
| P（横軸、確率） | 1辺あたり感染確率。SIRで `P=λ/(λ+μ)` |
| P（SPIRの状態） | presymptomatic、感染性があるがobserverから不可視の状態。確率Pとは別 |
| φ、Φ | observer割合。横軸の感染確率Pとは別 |
| λ | 1感染可能辺あたりの連続時間感染率 |
| μ（SIR） | I→R回復率 |
| μ₁、α（SPIR） | P→I発症率 |
| μ₂、μ_I（SPIR） | I→R回復率 |
| R∞ | 最終感染経験者数/N。予防的に免疫化された人数は含めない |
| C | 全nodeの平均局所クラスタリング係数 |
| LCC | 元networkの最大連結成分。R∞そのものではない |
| U | observerと、その近傍間の感染不能辺を除いた後の残余最大連結成分割合 |

### SIRとSPIR

SIRは `S→I→R`。SPIRは `S→P→I→R` で、PとIの両方が他者を感染させる。observerが検知するのはIであり、Pへの感染時点には検知しない。SIRの初期感染者はI、SPIRはPで始める設計が使われている。

感染可能な全SI辺（SPIRではSP辺も含む）を保持し、その辺集合から一様にイベントを選ぶGillespie実装。感染者を一様選択してから近隣を一様選択する近似とは異なる。

### 1辺感染確率をそろえる比較

SIR:

`P_SIR = λ/(λ+μ)`、逆変換 `λ_SIR = μP/(1-P)`。

SPIRの一般形:

`P_SPIR = 1 - [μ₁/(λ₁+μ₁)] [μ₂/(λ₂+μ₂)]`。

以前のTransmissionComparisonMain等の等感染率比較では `λ₁=λ₂=λ`。逆変換は

`λ_SPIR = {-(μ₁+μ₂)+sqrt[(μ₁-μ₂)^2+4μ₁μ₂/(1-P)]}/2`。

特に `μ₁=μ₂=μ` なら `λ_SPIR=μ[(1-P)^(-1/2)-1]`。

実装: [TransmissionProbability.java](../app/src/main/java/observermodel/spir/TransmissionProbability.java)。直近の総合比較・引き金I包含比較・相図runnerは[MatchedRates.java](../app/src/main/java/observermodel/comparison/MatchedRates.java)を用い、`λ₁:λ₂=1:1,2:1`と`μ₁:μ₂=1:1,2:1,3:1`の6通り、`μ₁+μ₂=2`を扱う。等λの上式だけを全条件へ適用しない。同じPでも、SIRとSPIRでは感染期間分布と同じ感染源から複数隣人への伝播相関が異なるため、R∞の完全一致は一般には要求されない。介入があると検知タイミングも異なる。Pは介入がない1辺での伝達確率であり、介入後の実効感染確率そのものではない。

### 比較条件は段階によって違う

| 比較設計 | 固定する条件 | 保存例 |
|---|---|---|
| 早期SPIR探索 | 平均感染時間 `1/α+1/μ_I=1/μ_SIR`、λ固定 | `copy/weekly_presentation/spir_exploration/` |
| 統制改善 | 平均感染時間に加えてP（旧資料ではT）も固定 | `copy/weekly_presentation/spir_matched_T/` |
| 等しい段階率 | `μ₁=μ₂=1`、SIR/SPIRのPを固定 | `copy/psir_pspir_comparison*/` |
| 発症率探索 | `μ₁=0.4,0.6,0.8`、`μ₂=1`、P固定 | `copy/spir_onset_sweep_n10000/`、`...n100000/` |
| 率の算術平均固定 | `(μ₁+μ₂)/2=μ=1`、P固定 | `copy/psir_pspir_mu_split*/` |

`(μ₁+μ₂)/2=1`は、平均滞在時間 `1/μ₁+1/μ₂` の固定ではない。過去の発症率探索CSVを、現在の `μ₂=2-μ₁` のrunner設定だけで再生成できると思わないこと。

## 3. 研究経緯

### A. 有向SAR・EBCMの基盤（Gitで確認できる2026年1〜8月）

- 1月: Java/Gradle、CSR有向グラフ、configuration model、閾値付きSAR。
- 2月: 複数の次数分布・有向/無向BA、C/Python EBCM、`PowPow`/`SameInOut`、実network（ego-Twitter、Google+、Higgs）と辺反転。
- 3月: Gillespie SAR、エッジリスト読込、bond percolation。
- 7月: `SchwartzDirectedSF`、入出次数分布と相関の設定。
- 8月: SAR/EBCMの設定更新。Gitの最新コミットは `89696f2`（2026-08-04）。

Notebook [directed-ebcm.ipynb](../notebooks/directed-ebcm.ipynb)の題名は「有向ネットワーク上の行動採用モデルが示す爆発的拡散」。初期採用者を除いた実効採用割合 `(R∞-ρ₀)/(1-ρ₀)`、あと1回の受信で採用するsubcritical node割合、EBCMとsimulationの比較を扱う。

中心コード: `app/src/main/java/sim/`、`c-lang/ebcm/`、`notebooks/utils/`。observer研究の無向グラフ実装は別packageであり、有向SARと混同しない。

### B. Takaguchi observerモデルの再現

- 原論文: Phys. Rev. E 90, 012807 (2014)、arXiv:1312.6468v2。
- 正式TeXと著者図: `copy/reference/paper_source/vaccine20140712_final.tex`、`copy/paper_exact/original_reference/`。
- 図2: power-law configuration network、N=10000、指数3、最小次数2。observerとrandom vaccination、発動observer/追加免疫、次数別感染/免疫化。
- 図3: degree-4 RRの低C/高C比較、φ=0.1、感染率掃引。
- 再現条件と独自変更条件を `paper_exact` と `requested_variant` に分けた。

次数分布の整数 `k^-3` の直接正規化では平均次数約3.19になり、連続べき分布を整数化する生成へ改良して約3.98にした経緯がある。どちらも「完全に同じ生成条件」と呼ばない。

`copy/figure2_continuous_best/README.md`には、改良後(a)と以前の(b)(c)を組み合わせたプレビューである旨が明記されている。全panelが同一の新条件で完走したと扱わない。公開乱数・生成詳細に制約があるので、「論文との完全一致」ではなく公開条件に基づく統計的再現とする。

### C. 通常SIRの理論照合とクラスタリング

- observerなしのER/RR/BAで連続時間SIRを確認。
- `κ=(<k²>-<k>)/<k>`、`P_c≈1/κ`、`λ_c=μP_c/(1-P_c)`。ER平均次数4では `P_c=1/4`、`λ_c=1/3`。RR次数4では `P_c=1/3`、`λ_c=1/2`。
- ER別N・別seedの短時間追試では、有限流行平均規模のピークλ≈0.34。厳密な有限サイズ臨界点推定とは区別。
- BAでは相関・有限サイズの影響があり、次数モーメント式は近似基準。
- observerありの `1/[(1-φ)κ]` は局所木近似・感染不可observer等の仮定を持つ基準。感染可能・自己防御なし条件へ無条件に流用しない。

ER起点の次数保存greedy rewiringはN=100000でC≈0.129に停滞。一方RR起点はC=0.5へ到達した。C≈0.129はER次数列の数学的上限ではなく、使った交換法と試行上限による到達限界。

元LCCと残余Uを併記し、Cによる単純な分断とobserverによる抑制を分離。高Cで元graph自体が分断される領域もある。ring latticeからCを下げる `RewiredClusteredGenerator` と、RRからCを上げる原論文型の作り方も別。

### D. SPIRと公平比較（2026-10-20の週次資料を確認）

Pは感染性があり検知不能、Iで初めて検知。平均感染時間をそろえてλを固定すると、α≈1.5〜2付近にR∞の山が見えた。しかしα=2、μ_I=2、λ=1ではSPIRのPは5/9、SIRは1/2であり、検知遅延と感染力の変化が混在していた。

平均時間とPを同時固定した追加計算では、共通した明瞭な山は確認されなくなった。200反復ではCIも広いため、「αの効果がない」とも断定していない。

平均R∞を、大流行確率と大流行時規模に分解した。大流行の `R∞≥0.01` は操作的な定義であり理論臨界点ではない。0.5〜5%の閾値感度も保存されている。

### E. 配置・情報・費用の検討

random、high-degree、acquaintance、不完全次数観測による配置を比較。BA独立10graphで追試した結果があり、単一graphの予備結果とは区別する。

φ=0.02のBA、SIRについて、保存されたnetwork間集計はおおむね次のとおり。

| 配置 | 平均R∞ |
|---|---:|
| observerなし | 0.514374 |
| random | 0.405618 |
| acquaintance | 0.194764 |
| high-degree | 0.015873 |
| 接触の25%を独立観測して次数推定 | 0.022400 |

出典: `copy/weekly_presentation/research_expansion/data/ba_placement_robustness_aggregate.csv`。high-degreeの値は資料中の丸め表記や過去版と微差があるため、値を使う際は対象CSVを指定する。

辺端カバー率、observer1人あたり感染減少数、`J=R∞+cq`の仮想費用も解析。qは独立な接触欠測という単純モデル、cは仮想換算費用であり、政策の実証評価とはしない。

### F. 最近のP統制比較・段階率配分・初期感染者数

ER/RR/BA、N=10000/100000、各条件1000回で、横軸Pをそろえた比較が保存されている。

- observerなしでSIR/SPIRを比較。
- φ=0.05,0.10,0.30でobserverありへ拡張。
- 発症率0.4,0.6,0.8、回復率1の比較。
- `(μ₁+μ₂)/2=1`で `(0.5,1.5),(1,1),(1.5,0.5)`、その後 `(0.25,1.75),(0.75,1.25)` を追加。
- 初期感染者10人の結果も存在。P=0でR∞=0.0001、N=100000なので、10人の基準と整合。
- observerも感染対象にした比較、P=0.1刻みの一式、その後の0.01刻みの実計算。

[TransmissionComparisonMain.java](../app/src/main/java/observermodel/spir/experiment/TransmissionComparisonMain.java)が主なdriver。`observerCanBeInfected`と`initialInfected`はCSVの独立列に記録されないため、CSV単体からそれらを断定せず、保存資料・実行引数を併用する必要がある。

### G. この会話で起きた修正

1. ユーザーはN=10000、1000回平均、横軸P・縦軸R∞でobserver感染可否のSIR比較を依頼。
2. 最初にPをφと取り違えた。`out/sir_observer_comparison/`はφ掃引であり、この依頼への正しいP掃引結果として使わない。
3. P=`λ/(λ+μ)`へ修正したが、以前の感染可能条件は自己防御なしで、observer初期感染も許していた。`out/sir_observer_p_comparison/`の2曲線の差にはこのモデル差が入った。
4. 論文TeX・本文と小規模例を照合。論文型は感染者本人をIのまま残して他の隣人を免疫化する。即時感染者隔離は別の規則。
5. observerに感受性があっても、検知時に自身を即時防御し、初期感染者を同じ非observerにそろえると、SIRでは感染不可条件と同じ過程になることを検証。
6. 小規模2400組で試行ごとに感染者数・流行時間・非observer状態が一致。3node経路の解析解も検証。
7. N=10000、φ=0.10、P=0..0.99、0.01刻み、1000回、ER/RR/BA、4条件で計120万試行。修正2条件の全300点で平均R∞等が一致。全JUnit成功。

詳細: [sir-observer-equivalence.md](observer-model/sir-observer-equivalence.md)。修正データ: `out/sir_observer_p_corrected/`。

このSIRの一致は即時自己防御・非observer初期感染という条件付きの検証結果である。SPIRや、感染者本人を隔離するモデルへ自動的に一般化しない。

## 4. すぐ参照する成果物

| 目的 | 主な保存先 | 確認内容 |
|---|---|---|
| 原論文 | `copy/reference/paper_source/` | TeX・EPSが存在 |
| 図2の再現 | `copy/figure2_exact_requested/`、`copy/figure2_continuous_best/` | 条件・混合panelの注意はREADME参照 |
| 構造解析 | `copy/clustering_012_explanation/` | ER停滞とRR到達C |
| 通常SIR理論照合 | `copy/ordinary_sir_network_validation*/` | N=10000:363行、N=100000:123行。後者も実CSVは1000runs |
| 週次発表 | `copy/weekly_presentation/` | README・台本・16頁PDF・追加解析 |
| 60分統合発表 | `copy/final_one_hour_presentation/` | 29枚PDFと台本 |
| P固定・observerなし | `copy/psir_pspir_comparison*/results.csv` | N=10000/100000、各114行 |
| P固定・observerあり | `copy/psir_pspir_observers_n10000/`、`...n100000/` | 各342行 |
| 発症率探索 | `copy/spir_onset_sweep_n10000/`、`...n100000/` | 各1026行。旧版はSIRの反復出力があり、独立条件数と行数を同一視しない |
| 率配分・observerなし | `copy/psir_pspir_mu_split_n100000/` | 228行 |
| 率配分・observerあり | `copy/psir_pspir_mu_split_observer_n100000/` | 最初684行、5配分版1026行 |
| 数値立上がり | 同上 `onset_pc_values.csv` | 54行、1%・5% crossingと初期seed基準 |
| 初期10人 | `copy/psir_pspir_initial10_observer_n100000/` | 702行、P=0..0.60 |
| 感染可能observer | `copy/psir_pspir_observer_infectable_n100000/` | 0.1刻み630行、0.01刻み5733行の網羅確認は下記参照 |
| この会話のSIR修正 | `out/sir_observer_p_corrected/` | 1200行・4条件、`verification.json`で一致確認 |
| 復習時点のCSV一覧 | `out/research-review/artifact_inventory.json` | 38ファイルの行数・列・条件・snapshot checksum |

`copy/psir_pspir_observer_infectable_n100000/figures_pstep001_interpolated/`は0.01刻みの補間図。`results_pstep001_actual.csv`の実測0.01刻みとは別。補間点を追加simulation点とは呼ばない。

100万node設定ファイルは存在するが、ファイルの存在だけで本計算完了としない。`out/spir-fine-lambda-n1000000/lambda_sweep_summary.csv`は復習時点295行・ERの一部のみ。N=100000のfine-lambda集計は4812行を確認した。alpha集計がheaderのみの実験はalpha掃引を行った証拠にしない。

## 5. 復習中に進行・CSVの全条件到達を確認した計算

2026-10-26 19:16 JST頃、開始から約12時間のJava計算が動作中。読み取りのみ行った。

```text
main class: observermodel.spir.experiment.TransmissionComparisonMain
--n=100000 --runs=1000 --parallelism=8
--phis=0.05,0.10,0.30
--onsetRates=0.25,0.50,0.75,1.00,1.25,1.50
--pStart=0 --pMax=0.90 --pStep=0.01
--observerCanBeInfected=true --quiet=true
--output=copy/psir_pspir_observer_infectable_n100000/results_pstep001_actual.csv
```

当時のPIDはwrapper=30555、Gradle=30566、実験=30575。PIDと進捗は時点情報であり、次回必ず読み直す。

19:16:16時点では5538/5733予定行。RR・φ=0.30・SPIR・μ₁=1のP=0.77まで確認。未完の箇所はその後更新されるので、完成時点の値として引用しない。過去の短い `results.csv` は83行の別出力であり、現在の出力先と取り違えない。

復習終了前の追記: 同CSVが5733/5733行に到達。3network × 3observer割合 × (SIR 1条件 + SPIR 6配分) × 91点の全63groupを確認し、全groupにP=0..0.90が0.01刻みで存在、重複・欠損なし、N=100000、各点1000回、SIR/SPIRのPとλの換算式も整合することを検証した。これによりCSVの予定条件網羅は確認できた。プロセスの正常終了コードはこの復習では取得していない。検証snapshotは `out/research-review/completed_dense_sweep_verification.json`。最初のinventoryは計算途中のsnapshotなので、その行数とは区別する。

この実験は直前のSIR自己防御修正より前に開始した従来の感染可能条件。既存`simulate` overloadは従来動作を維持しており、現在の`TransmissionComparisonMain`も新しいSIR自己防御APIには切り替えていない。この実験のSIRを修正後の即時自己防御モデルと呼ばない。

## 6. 別モデルとして残るSIRQ

`sim/simulation/SIRQSimulator.java`にはS1/S2/I/Q/Rのモデルも存在する。S2本人またはその直接近隣が感染すると感染者を即時Qにし、Qは他者に感染させない。有向networkでは入隣接・出隣接を監視する。

これは論文型observerが感受性隣人を免疫化するモデルとは異なる。「検知された感染者を隔離する」という議論を行う際は、この既存SIRQとの関係を確認する。

## 7. 未解決点と今後の作業で守る前提

- observerの感染可能性、検知時自己防御、感染者隔離、検知後のobserver機能の維持、初期感染者候補を別々のモデル仕様として確認する。
- 小規模SIR一致の確認を、保存済みSPIRの感染可能条件が適切だという証拠には使わない。
- 過去の結果を再利用するときは、どの比較設計・node数・初期人数・observer条件・乱数単位かを特定する。
- 1graphで1000回の流行平均と、独立graph間平均は別。CIの独立単位も区別する。
- 大流行の数値crossing、局所木近似のP_c、有限流行規模ピークを同じ「転移点」として混ぜない。
- 古いREADMEと実CSVが食い違う例がある。N=100000通常SIRの「200回」という古い記載に対して、実CSVは1000回。成果を報告する際は両者を照合する。
- Git上の現在のbranchはmain。observer関連のコード・資料・結果の多くは未追跡であり、Gitログだけでは最近の研究経緯が分からない。今回は整理のためのcommitやファイル移動を行っていない。
- 残っていない対話内容や、保存されていない判断は推測で補わない。復習できた資料と、この会話で明示された指示を前提に次の作業を進める。

## 8. 復習後にユーザーが明示した新規比較（2026-10-26）

ユーザーはN=10000・各点1000回平均のSIR/SPIR比較を依頼した。observerは隣のIを検知するとそのI以外の隣人を隔離し、自分自身も防御する。SPIRのPは不可視でobserver自身も感染し得る。確認への回答として、ユーザーは「Pも隔離する」と明示した。

今回の新規実装ではSだけでなく既感染P/Iも隔離し、隔離後の伝播を停止する。既感染者のP->I->R進行とR_infへの算入は維持する。検知のきっかけのIは除外する。監視は固定graph上で継続する。初期感染者は両モデルとも非observer1人。SIRではobserver感染が一度も起こらないことをrunごとに検証する。

実験はER/RR/BA、phi=0.05,0.10,0.30、mu=1、mu1=0.25,0.5,1.0,1.5、従来の率算術平均固定に合わせmu2=2-mu1、P=0..0.90・0.01刻み。SIR/SPIRで同じPになるようlambdaをそれぞれ逆算する。4,095条件、計4,095,000試行。

新規API: `SpirSimulator.simulateReactiveObservers`。既存のAPIは過去のモデルの動作を維持。driverは`ReactiveObserverComparisonMain`、設定は`config/reactive-observer-n10000.properties`、出力は`out/reactive_observer_sir_spir_n10000/`。詳細な規則、seed、分母、再現手順は出力先READMEに記録した。前節までの「Sだけを隔離する」旧モデルやSIRだけの一致確認と混同しない。

本計算完了: 全4,095条件・4,095,000試行が正常終了。P換算・条件網羅・隔離会計の自動検証も成功。SIRのobserver感染は全条件で0。比較図は`figures/sir_spir_all_mu1.png`、5ページPDFは`figures/sir_spir_comparison.pdf`。

## 9. Observerを経由したすり抜けの検証（2026-10-27）

ユーザーは「Pからobserverが感染し、その先のPが隔離前にさらに感染させる頻度」と、SIR/SPIRの立ち上がりが似て見える理由を質問。感染元・時刻・発症・検知を追跡し、observerからの伝播だけを禁止する対照を追加した。

147 network/phi/P点、1323条件、各1000回、計1,323,000試行。通常条件は前回と同じseedの再現であり、独立標本の追加ではない。通常735条件のR∞等は前回と一致。感染木の全子孫について近傍外への初回感染を測定した。

RR・phi=.30・P=.50で検知前のescape試行率はmu1=.25/.5/1/1.5について51.8%/49.1%/39.6%/26.6%。mu1=.25のR∞は通常.049660、observer伝播禁止.011975、SIR.009572。observer経由経路の寄与が確認された。同条件で感染Oの約73.3%の系統は近傍内で終わるが、複数Oの感染が重なるので試行単位のescape率は高い。

平均R∞=1%の数値crossingも同じではなく、RR・phi=.30でSIR .5009、SPIR(mu1=.25) .4546。paired bootstrap差の条件付き95%区間は[-.0489,-.0420]。真の無限サイズ臨界点との差とは区別する。P=.30でもescapeは9.6%起きるが、同mu1条件の平均感染者4.781人、100人以上0/1000だったので、局所escapeだけでは大流行の持続を意味しない。

詳細: [OBSERVER_ESCAPE_ANALYSIS.md](observer-model/OBSERVER_ESCAPE_ANALYSIS.md)。出力: `out/observer_escape_diagnostics_n10000/`。`ObserverTransmissionTrace`と`ObserverEscapeDiagnosticMain`、イベント記録の有無で元の過程が変わらない単体テストを追加した。

## 10. 事前精査付きER・BA本計算（2026-10-27、完了）

ユーザーは今後のsimulation前にコード精査・予想の記録・実行後照合を行うよう明示した。この方針をAGENTS.mdのResearch Simulation Validationへ追記した。

新規本計算はER/BAのみ、N=100000、各点1000回、非observer初期感染者1人、Φ=.1/.3/.5。SIR μ=1、SPIR(μ1,μ2)=(.5,1.5),(1,1)。λ軸は共通λ=λ1=λ2、P軸は同じPになるようモデル別にλを逆算。既感染Pも隔離し、検知されたIは除外、監視は固定graph上で継続する。

使用graphを流行前に生成・保存して検証した。ER実測平均次数3.99516、巨大成分.98020。BA平均次数3.99994=4-6/N、巨大成分1。試走72条件×20回は本計算に混ぜず別保存。

observerの3分類は今回は閉近傍外escapeではなく、感染木の直接の子による再伝播を使う。①Oから誰にも伝播しない、②Oから子への伝播はあるが子からの伝播なし、③子から再伝播あり。検知Iは隔離除外なので検知後にその子が再伝播する場合も③へ含め、③検知前ありと③検知後のみを別記。各試行で①+②+③=感染O、③=検知前あり+検知後のみを検証した。感染Oが0の条件付き割合は未定義。

粗走査1080条件、適応追加477条件、合計1557条件・1,557,000試行が完了。36曲線すべてで平均R∞=1% crossingを0.005幅の実測点で挟み、bootstrap500回の95%区間も取得。0.1%/5%は感度指標であり、5%は一部で走査範囲内未到達。BA・Φ=.5・SIRの交差付近ではMC変動で最初の交差位置が動いたため、未実測区間を追加して処理し、曲線を修正して位置を固定していない。

P軸の主な1% crossing（有限Nの操作的な立ち上がり）:

| network | Φ | SIR | SPIR μ1=.5 | SPIR μ1=1 |
|---|---:|---:|---:|---:|
| ER | .1 | .310322 | .304565 | .305707 |
| ER | .3 | .419011 | .395952 | .415269 |
| ER | .5 | .603584 | .526798 | .573743 |
| BA | .1 | .244647 | .240857 | .242521 |
| BA | .3 | .404432 | .395373 | .405475 |
| BA | .5 | .621028 | .550252 | .602684 |

予想に沿う点だけでなく、BA Φ=.3 SPIR μ1=1の点推定がSIRよりわずかに高い結果も保持。小さな差を直ちに有意差とはしない。λ軸のonsetをPへ換算した値とP軸の直接onsetは、18組全てで95%区間が重なった。

全JUnit56件が成功。本計算の全条件で換算式、初期seed除外、SIRのobserver感染0、ゼロ感染率、3分類の会計、隔離後伝播禁止、成分上限を検証。source・graphのchecksumも確認。

詳細: [AUDITED_ER_BA_STUDY.md](observer-model/AUDITED_ER_BA_STUDY.md)。実行入口`AuditedObserverStudyMain`、graph精査`AuditedStudyNetworks`、3分類`ObserverOutcomeClassifier`、集計/作図`notebooks/audited_observer_study.py`。

成果物は`out/audited_observer_er_ba_n100000/`。23ページPDF `audited_observer_report_ja.pdf`、`results.csv`、`onset_values.csv`、`prediction_checks.csv`、`observer_hypothesis_comparison.csv`、`axis_consistency.csv`、`points_r1000/`、source/graph snapshotを保存。全ページのPNGとcontact sheetを確認した。

## 11. 今回確認した過去の会話と資料（2026-11-04）

ローカルのCodex会話ログ2本を読み、ユーザーの依頼順序を確認した。

- `~/.codex/sessions/2026/10/26/rollout-2026-10-26T18-38-55-01a17793-c3df-7180-b074-4e3fea9e78f2.jsonl`: SIR一致検証、SPIR比較、すり抜け、ER/BA精査、ER/SF総合比較、細分化、逆転検証、引き金Iを含める変更まで。
- `~/.codex/sessions/2026/10/26/rollout-2026-10-26T19-32-33-01a177c4-e0e0-77d2-9131-089926d944cd.jsonl`: 理論計算、observer同士の隔離と初期P/Iの仮説、SF次数分布とPの定義への質問。

ファイル名の日付は会話開始日であり、全発言の日時を表さない。ここにない会話、削除済みの会話、他サービスの非公開履歴まで復元したとは扱わない。今回は既存資料の復習のみで、新しい研究simulationは起動していない。

PDFKitで引き金I包含比較（6ページ）、機構診断（16ページ）、独立再現検証（18ページ）のページ数と各冒頭3ページの本文を直接確認し、README・研究メモと照合した。29ページの旧統合発表は文字抽出が崩れるため、対応するREADMEと発表台本で内容を補った。全PDF全ページの図を今回あらためて視覚精査したという意味ではない。

## 12. 総合比較と逆転現象について到達したこと

ER/configuration SF、平均次数4/8、N=100000、初期非observer100人、各点100回、6通りの段階率比を比較。その後Pを0.01刻みにし、初期1人、C約0.5の追加networkへ拡張した。詳細は`out/overnight_sir_spir_20261030/README.md`。clustering追加networkは定次数clique-motif型で、元のSFと同じ次数分布ではない。

旧モデルでは、新しい隣人Iの検知とobserver自身のIへの発症で発動する。自身は常に隔離。隣人検知では引き金Iを除外し、自己発症では隣人全員が対象。モデル1は全対象隔離、モデル2は隣人ごと50%隔離、モデル3は忠告ごとに受け手の感染hazardを半減する。隔離後も元graphで監視・再発動し、隔離P/Iの病期進行と最終感染者への算入を維持する。

同じ無介入の1辺感染確率Pでも、SIRの平均R∞がSPIRより大きい条件が見つかった。現在の証拠は次のように分ける。

- **機構の対照実験**: `docs/observer-model/OBSERVER_MECHANISM_EVIDENCE_20261103.md`、`out/observer_mechanism_evidence_20261103/observer_mechanism_evidence_ja.pdf`。ER4、phi=.3、初期100人の4つのPで各対照1000回。observer自己発症時の発動を外すと、逆転があった3点で順位が逆転した。自己発症により感染元P/Iも隔離する作用が重要。隔離されたobserverの監視が停止するという説明は実装と一致しない。固定graph条件での証拠である。
- **独立graph・サイズ・実装の照合**: `out/sir_greater_spir_verification_20261103/SIR_greater_than_SPIR_verification_ja.pdf`。主計算363200試行、24graph、最大N300000。別方式照合・機構対照・小規模CTMC検証の試行は主計算と別集計。
- **有限graphでの存在証明**: `docs/observer-model/SIR_GREATER_SPIR_STAR_PROOF_20261103.md`。9nodeと20nodeの星形で有理数による厳密計算。9nodeの期待感染人数差は757/35840>0。ERアンサンブルの定理や無限サイズの転移点の証明ではない。

これらは引き金Iを除外する旧モデルでの結論である。次節の変更版への自動的な一般化はしない。

教授の提案を受けた固定phi/Pでのlambda1・mu1探索は`out/transition_fixedP_pilot_20261031/`と`out/direct_lambda_mu_spread_20261103/`。有限サイズの大流行確率や数値crossingと真の臨界点を区別する。fの意味は資料ごとの定義を確認し、observer割合phiと取り違えない。

## 13. 直近の依頼: 引き金Iも含めた隔離への変更

保存された直近のユーザー依頼は、以前の約300ページの比較を「隣のIを検知したら、そのIも含め周囲を隔離する」規則で再現すること。observer自身の発症による介入、病期進行、隔離後の監視は維持する。

最初に旧版の図中14ページ（viewerでは15枚目）、ER4/phi=.3/初期100人を変更し再計算。`out/include_trigger_quarantine_page14_20261103/page14_include_trigger_comparison_ja.pdf`は6ページ。`verification.json`に700条件・70000本試行、元graph/observer配置/初期node一致、変更点が引き金Iの包含だけであることを記録している。実装は`notebooks/IncludeTriggerSimulator.java`。

その後の全条件再計算は**進行中**。出力先は`out/include_trigger_full_20261103/`。2026-11-04 17:49 JSTの`PROGRESS.md`ではinitial100段階の17091/28000条件、各100回、completed_stagesは空。STATUSは更新される時点情報であり、次回は必ず読み直す。前後の読取で完了条件数が増加していた。現在のPIDは永続的な再開根拠にしない。

`initial100/experiment.json`でN=100000、ER4/SF4/ER8/SF8、P=0..0.99・0.01刻み、非observerから重複なし同時初期化、SIRはI/SPIRはP、6段階率比、mu1+mu2=2、引き金Iを隣人操作へ含めることを確認した。モデル2/3の全対象への適用は実験仕様とsource snapshotを読み、全隔離のモデル1と区別する。

今回の復習ではworkerを起動・停止・再開せず、既存計算・結果を変更していない。旧版PDFを変更版の完了成果として案内しない。次の作業はSTATUS/PROGRESS、段階ごとのverification、PDFの有無を読んでから決める。

## 14. 記号・SF生成・今後の継続方針

SPIRのPのユーザー定義は

`lambda1/(lambda1+mu1) + mu1/(lambda1+mu1)*lambda2/(lambda2+mu2)`

であり、`1-[mu1/(lambda1+mu1)]*[mu2/(lambda2+mu2)]`と同値。これは無介入の1辺感染確率で、平均感染率やobserver介入後の実効値ではない。SIR/SPIRはPを一致させて比較する。全率の単純な和・平均を合わせる比較へ勝手に変更しない。

`out/reply_audit_sf_and_P_20261103/README.md`では、SFは指数3を目標とした生成であり、3未満を指定した実験ではないと確認。N100000・次数cutoff316。SF4の次数和補正は399495→400000、505回の+1、変更504node。SF8は795722→800000、4278回の+1。有限サイズでの見かけの立上がりを無限サイズ閾値0の議論と混ぜない。P=1は本計算点ではなく、最大は.99、SIR mu=1固定でlambdaを逆算している。

今後はこの記録を既読の前提として会話を継続する。新しい本計算の前にはAGENTS.mdどおりモデル・初期化・率・平均単位・予想を明記してコードとnetworkを精査する。図の前に条件と何を見る図かを説明し、比較図と保存先を分かりやすく案内する。過去のユーザー発言は研究経緯の根拠であり、今回の復習依頼だけで新しい計算を追加起動する指示とは解釈しない。

## 15. 引き金I包含版の完了結果と旧版からの変化（2026-11-04 19:55確認）

### 実装と比較条件

新実装は[IncludeTriggerSimulator.java](../notebooks/IncludeTriggerSimulator.java)。旧[ComparisonSimulator.java](../app/src/main/java/observermodel/comparison/ComparisonSimulator.java)との差分はclass/constructor名と、隣人操作の`if(target==trigger)continue`を削除した点。旧app側のclass自体は変更されていないため、entry pointだけを見て最新版と思わないこと。

モデル1は引き金Iを含む全隣人を隔離。モデル2は全隣人を各発動で独立50%隔離。モデル3は全隣人へ忠告し、受け手の感染hazardを忠告ごとに半減する。モデル3の引き金Iに対する操作は忠告であり、必ず隔離する操作ではない。observer自身は全モデルで隔離する。

observerの自己I発症でも介入する。隔離・回復後も元graph上で監視する。隔離P/Iも進行してRへ入り、R∞に数える。初期nodeは非observerから重複なしで同時に選び、SIRはI、SPIRはPから開始する。現在のkernelは感染辺への一様提案と率・忠告による受理/棄却を使い、棄却時も時間を進める連続時間過程である。

大規模initial100段階はN100000、ER4/SF4/ER8/SF8、phi=0/.1/.3/.5、P=0.. .99の0.01刻み、3介入と6率比、各100回、28000条件・280万試行。平均は初期感染者と早期終息を含む。元の固定graph・observer配置・初期node選択規則を維持。実測平均次数はER4=4.00076、SF4=4、ER8=8.02024、SF8=8。ER4のLCC割合は.97991。SFはBAではなく、指数3目標・cutoff316の次数指定型である。

### 完成成果と検証の範囲

| 計算 | 状態・試行数 | 参照先 |
|---|---|---|
| 大規模initial100 | 28000条件×100回=280万、完了・producerによるraw全件検証済み | `out/include_trigger_full_20261103/initial100/verification.json` |
| 元viewer 1〜97ページ対応PDF | 97ページ、19:10に完成 | [完成PDF](../out/include_trigger_first97_20261104/SIR_SPIR_include_trigger_first97_ja.pdf) |
| 縮小版 | N2000・初期2人、28000条件×20回=56万、完了・raw検証済み | [縮小版PDF・97ページ](../out/include_trigger_small_n2000_r20_20261104/SIR_SPIR_include_trigger_small_97pages_ja.pdf) |
| 大規模initial1 | 19:54:55時点6594/28000条件、進行中 | `out/include_trigger_full_20261103/STATUS.json` |

今回の復習では大規模results.csv全28000行の件数・反復数・P逆変換・SIR observer感染ゼロと選択条件の旧新表一致を再確認した。2つの97ページPDFとpilot PDFは、実ファイルのページ数とSHA256がmetadataに一致した。全生データの再検証や全PDFページの再視覚精査を今回実施したという意味ではない。

縮小版の独立4node CTMC照合24万試行、smoke2520試行は56万の主計算と別枠。保存されたGradle結果は71件成功・失敗/エラー/skipゼロ。今回は文書と既存出力の確認のためGradleを再実行していない。縮小版は別graph/seed・SF cutoff44で、20回の固定graph内変動を表す。サイズだけを変えた厳密な対照や、graph間不確実性の評価には使わない。

### 旧版の逆転を新規則へ持ち込まない

ER4・phi=.3・モデル1・初期100人・両率比1:1、各100回の**平均R∞**を旧新で照合した。同じ固定graph条件であり、下表は無限サイズの定理ではない。

| P | 旧SIR | 旧SPIR | 引き金I包含SIR | 引き金I包含SPIR |
|---|---:|---:|---:|---:|
| .30 | .0055592 | .0052038 | .0013274 | .0026806 |
| .40 | .0416201 | .0239355 | .0014932 | .0050033 |
| .50 | .1083191 | .0931950 | .0017264 | .0157614 |
| .60 | .1627450 | .1636922 | .0020385 | .0779157 |

旧版では.3/.4/.5でSPIRが下回ったが、この変更版の同条件ではSPIRが上回る。新規則ではSIRの感染者がIになった直後から近隣observerに自身も隔離される。SPIRには検知できないP期の伝播が残る。コード上のこの差と数値結果を結び付ける一方、全graph・全率比・全介入で常に同じ大小関係という主張はしない。

旧版の独立24graph・最大N300000での再現、自己発症規則の対照実験、9/20node星形の厳密な存在証明は有効な既存成果として残る。ただし、その証明・機構診断は引き金Iを除外するモデルに対するものである。

## 16. 新しいP–phi相図研究（2026-11-04開始、進行中）

出力先は`out/phase_plane_sir_spir_20261104/`、driverは[phase_plane_study.py](../notebooks/phase_plane_study.py)と[PhasePlaneStudy.java](../notebooks/PhasePlaneStudy.java)。事前の`predictions.json`・`CODE_AUDIT.md`にモデル、予想、不変量、段階検証、精査座標の選択規則を保存済み。引き金I包含kernelは検証済み大規模版のsnapshotと同じhashである。

研究上の問いは、平均R∞の差が「立上がり位置の移動」なのか、「大流行の発生確率」「発生した場合の規模」の差なのかを分けること。平均R∞だけから転移点の変化を断定しない。

- 対象はER/SF・平均次数4/8、phi=0.. .9・.1刻み、3介入、SPIRの6率比。無介入の1辺Pを一致させ、SIR mu=1、SPIR mu1+mu2=2。基本は非observer初期1人。
- **pilot完了**: N1000、各種類1graph、20回、P=.1刻み＋.99、両率比1:1。2464条件・49280試行。`pilot_VERIFIED.json`でraw件数・収支・率・初期node・source/graphを照合済み。[pilot PDF](../out/phase_plane_sir_spir_20261104/pilot_phase_plane_ja.pdf)は76ページで`final=false`。最終結果とは区別する。
- **maps段階**: N2000、各種類3独立graph、30回、P=.05刻み＋.99、6率比。49392条件・1481760試行の計画。19:54:46のSTATUSでは`activity=verify_raw`。生成終了と全件検証完了は区別し、`maps_VERIFIED.json`の成立を次回読む。
- **後続の計画**: 初期人口比0.1%（N2000で2人）、立上がり近傍P=.01精査・各graph150回、N1000/2000/8000・初期1人/0.1%・各80回、引き金I包含/除外の規則感度・各80回。実行済みかは段階別`*_VERIFIED.json`で確認する。

指標は無条件平均R∞、`Pr(R∞>=.05)`、`E[R∞|R∞>=.05]`。大流行の定義を.01/.10にも変えて感度を見る。数値的な立上がりは「平均R∞=.01の最初の上向きcrossing」と「5%以上大流行確率=.10の最初のcrossing」を主定義とし、他のcrossingも残す。未到達は欠測・打切りとして扱い、単調補正で曲線を強制しない。補間による境界推定を新しい実測点として数えない。これらは有限サイズの操作的指標で、無限サイズの臨界点ではない。

不確実性の独立単位はgraph/observer配置のreplicate。3graphを等重みに集計し、条件付き規模は大流行試行数で重み付けする計画。fixed graph内の多数試行を独立graphの代わりにしない。observer配置は同じランダム順列のprefixでphi間を入れ子にしている。SFはNとともにcutoffも変わるため、サイズ感度には次数分布の変化も含む。感度段階で同じseedを再実行する部分は、新しい独立標本として合算しない。

最終予定成果物は`P_phi_SIR_SPIR_report_ja.pdf`と`COMPLETED.json`。19:55時点では全段階完了を確認していない。条件付き感染observerの3分類はこの相図計画の分析対象には入っていない。observer感染率は全observerを分母とし、phi=0では未定義とする。

## 17. 今回の更新記録と次回の確認順序

今回追加した確認記録は[review_snapshot.json](../out/research_review_20261104/review_snapshot.json)、旧新の選択条件表は[ER4比較CSV](../out/research_review_20261104/ER4_phi03_full_quarantine_rule_comparison.csv)。再確認用[review.py](../out/research_review_20261104/review.py)は既存出力を読み、復習用の記録だけを書き出す。感染simulationは起動しない。

次回はまず2つの進行中研究のSTATUSと段階別verificationを読む。初期100人の97ページ再現と小規模97ページ版は完成しているため、待機中として再案内したり重複起動したりしない。今後の本計算も、AGENTS.mdの追加規則どおり**小規模→限定pilot→検証→拡大**の順に行う。今回の依頼は研究状況の復習・更新であり、進行中workerの停止/再開や新規本計算への指示ではない。

## 18. P≈.9以降のSPIR加速を説明する追加研究（2026-11-04夜）

今回はユーザーが新規検証とPDFを明示的に依頼したため、上記の復習だけの作業とは分けて追加計算を実行した。[記録](observer-model/HIGH_P_ACCELERATION_20261104.md)と[24ページPDF](../out/highP_spir_20261104/SPIR_highP_acceleration_theory_and_simulation_ja.pdf)を参照。

有限graph・observer配置固定、非observer無作為初期化、未検知P期、検知時のobserver自己隔離などの前提で、`Fmax−E[Rinf]=C/x+O(x^-2), C>0`を上界・下界・有限CTMCの有理関数性から導いた。無介入Pへの逆変換により`F(P)=Fmax−A sqrt(1−P)+O(1−P)`となり、高Pの傾きは`A/[2sqrt(1−P)]`に漸近する。P=.9という普遍的な転移や無限サイズの臨界点は主張しない。

ER4 phi=.3・10万node・初期100人・等率の区間傾きは1.364（.8〜.9）、3.793（.9〜.99）、17.894（.99〜.999）。独立3graphのN8000でも再現。P可視SPIRと無介入の対照を使い、横軸の逆変換だけでは加速の十分条件にならないことも示した。主計算＋高P追跡171300試行、独立3node CTMC照合120万試行、pilot600試行を別々に記録。

同日20:15の相図FINALIZED.jsonでは99ページ詳細版・10ページ説明版が完成済み。上記16節の19:55時点の進行中記述は歴史的snapshotとして読む。引き金I包含・初期1人の別大規模workerは20:59:36時点18696/28000条件で進行中。今回そこへ変更は加えていない。

## 2026-11-13 20時：ER4 Φ0〜.40転移点・新規block/FSS研究を開始

ユーザーが解析的導出までの追加計算を依頼。新規 `out/ER4_transition_blocks_FSS_20261113/`、Φ0〜.40を.05刻み、初期1、等率SPIRモデル1。AA（非observer同士）辺で木を切る再生ブロック導出：mA=4(1−Φ)、W=ΣA(1−exp(−λL))、B|W~Pois(mA W)、転移候補mA E W=1。内部履歴依存を維持。REGENERATION_AUDIT.mdに全scanの内部期待人数有限の十分条件rho(M_bound)<1を導出・数値検算。有限ERの極限・二次モーメント条件の証明は別。Φ0は厳密Pc=.25。

fixed-tree48条件/各algorithm576000軌跡、Φ0moment50万、小N2000独立2graph全Φ、N1万/4万/16万/64万の限定pilotを通過。stage A木上coarse2万→各近傍20万（必要時100万）blocksで数値根、stage Bは4サイズ×8独立graph×9Φ×17P×1000試行=4896000。Pcentresは木上根取得後に凍結、自由alpha/psi/yのmomentcollapse・graph200bootstrap・窓/最小N/独立2graph検査、失敗値は不採用。全newcode source frozen、既存running/cancelled設定は不変。worker.py PIDはworker.pid、STATUS/PROGRESS/ERRORを確認。初期ETA finite約1.2h＋木上/解析、暫定1〜3hと伝達。goal active。

2026-11-13 計算中の追加導出：`SMALL_PHI_DERIVATION.md` にPc(Φ)=.25+.73950961367456 Φ+O(Φ²)を得た。single-O-starのW期待値=.12762259658136を独立な1次元積分と有限CTMC後退方程式で照合、4P最大差2.8e-14、PoissonK>50 weighted tail bound3.4e-36。数値根へのfitは不使用。これは小Φ摂動展開で、Φ=.40までの閉形式ではない。`ANALYTIC_BOUNDS.md/.py` の解析上下限も別導出。ユーザー追加指示「図だけでなく予測・説明も」を反映し、元の凍結report.pyはそのまま、`explanation_report.py` が事前予測・計算中の導出・実測・解釈・CCDF予測振幅/freecollapseを含む追加PDFを作る。`post_checks.py` はmain+macro後に下側Pgap・独立root高精度追加計算をして同report実行予定。追加monitor各launcher.json追跡。ゴール継続用はCONTINUE.md。

追加の数学的進展：`SECOND_MOMENT_PROOF.md`。真の内部過程は「自分と親の発症だけで感染停止、それ以外の隔離なし」の連続型分岐上側過程に経路ごとに包含される。型=(mark,ownU,parentResidual)で条件付き独立、正作用素Kに対しh=1+Kh、hbarのExp積分はH=(I-tD)^−1 1、rho(tD)<1ならh一様有界。条件付きPoissonによりk=h²+Kk≤Amax³。したがって真のET²/EW²有限。臨界ブロック人数PGF展開＋tail Tauberianから局所木上の累積α=.5と振幅sqrt(2ET/(mA²EW²))/sqrtπを導出（有限ERの極限・ψ=2/3は別）。独立分割求積45条件で作用素恒等式最大誤差3.8e-13。`second_moment_sufficient_bounds.csv`全Φ/全探索範囲で十分条件成立。凍結済みの中間report/ANALYSISはこの追加証明を含まないため、最終説明PDF `ER4_transition_prediction_explanation_ja.pdf` に反映する。

## 2026-11-13 23時：転移点研究の追加検証と旧CCDFの再開

新研究stage1は20:45に全4896000有限ER試行完了。macro18条件54万完全木流行による平均恒等式も通過、post独立root高精度/低Pgapも完了。26ページ説明PDFあり。ただしstage1広域二次関数FSSのalpha推定は既知Phi0=.5を外す(a=.402,95%.334-.469)ため、その指数推定を普遍性結論に使わない。localTree finite2nd moment proofとsmallPhi一次式は別の数学的結果。

`out/ER4_transition_FSS_refinement_20261113/` を別datasetとして開始、stage2は4N10000/40000/160000/640000×16独立graph(8stage1再使用+8新規)×9Phi×3P(独立root中心±.001)×5000=8640000 NEW試行、23:15完了。全source/graph/seed/invariant gate通過。中心PでlogMq=bq+psi(q-alpha)logNを直接自由fit。Phi0exactPc.25でalpha=.490[.478,.503],psi=.680[.666,.695],直線N依存p=.918、前後.249/.251不適合。広域F関数近似バイアスを避ける。しかし高Phi有効moment-alphaは.47前後で.5を外す条件あり(有限N効果との区別必要)。追加原dataのlocalCDF slopes全Phi/全N/S8〜2048(全指定窓)は`local_CCDF_slopes.csv`、N640kの中間Sで多くは.5近傍。窓選別せず全表示。Pずれだけでは有効moment-alpha差を解決しない。

Supplement profile_analysis.pyは3実測Pのlogmomを局所補間し、logN共通冪則の曲がりが最小となるPを自由alpha/psiでprofile(探索的登録)。8/9phi採用、Phi.2境界bootstrap12.6%で未同定、他にも95%区間が探索端でclip。全PhiでP±.002の2endpointを追加計画(5760000 NEW試行)し`extension/run.py`を起動、旧3P設定不変。同じgraphとnewPにより全seed独立。全入力/marker検証。追加後stage2は5P計14400000、stage1との有限ER総数19296000。extension/analyze.pyが5Pの二次最小二乗profile/三次感度/500graphbootstrap/最小N除外、左右各endpoint率<.02などを検査予定。`final_report.py`は予測/導出/生CCDF/予測collapse/有効指数の不一致説明/局所傾き/閾値表を含む最終PDFを生成予定。activegoal未完、明確な検証が必要。

別の既存oldlong `ER4_two_sizes_r100000_CCDF_20261113` が22:49にdisk<5GiB guardでterminal終了していた。1571/1616条件(1万808/808、10万763/808)、最後Phi.4途中。23:15時点free19.8GiB、STOPなし、全frozenSHA一致/lock非占有を確認しERRORを`ERROR_disk_guard_20261113T224957.txt`へ保存、同じstudy.pyを保存chunkから再開(PIDはworker.pid)。モデル/grid/runs/seeds変更なし。ユーザーに明示。現在10万Phi.4残り計算中、元のcancelled研究は再起動しない。新stage2sourceとoldlongsourceは不変。first10(newCM初期1各10000)は20:40全2800条件完成済。

追記：stage2の5P局所profileはPhi.25だけ右端bootstrap6.8%が残り不採用。`extension2/run.py`でPhi.25のPcenter±.003を全4N×16graph×5000追加(640000新規、pilot別)し、7Pにする。他Phiは5P不変。combined stage2計15040000、stage1との有限ER総計19936000。`extension2/analyze.py`は`*_final.csv/json`を出す、過去3P/5P結果は保存。`final_report.py`/`audit_final.py`はこの最終データを使用予定。globalfirst-rootの単調性/finiteER極限の証明を主張しない。`ANALYTIC_OPERATOR.md`でQを内部+外部portカウントCTMCの可算過渡作用素として定義し、-QV=r, R=pi0^T(-Q)^-1r=1を解析的閾値方程式として明示。全Phiの初等関数閉形式ではないが、単なる実測fitではない。

2026-11-14ユーザー補足：欲しかったのは指数解析中心の18pではなくs–Pi(s)図。改訂済み20graph×5000=各P100000データからΦ.05〜.40のs=S/N対Pi(s)のみ2pを新規生成。`out/ER4_N10000_corrected_s_Pis_20261114/ER4_N10000_corrected_s_Pis_ja.pdf`、root **`ER4_1万ノード_改訂版_s_Pis.pdf`**。全8Φ・転移点近傍42曲線（通常5本、Φ.25は7本）、黒実線傾き−1/2基準（任意高さ）。平方根補償ではない。新規simulationなし、sourcehist/gridSHA不変、2nativeページ検査済み。旧101曲線の広域参考ではなく改訂近臨界データそのもの。元PDF保持。
