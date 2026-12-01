# 元研究の規模でのP–φ本計算（2026-11-04）

ユーザーからの明示的訂正：スモールスタートは正しさを確認して本計算へ移るためのもの。小規模結果のPDFは不要で、元研究と同じ規模で結果を出す。PDFは以前案内したパスへ上書きする。AGENTS.mdにも、pilotを本結果へ置き換えない方針を追記した。

## 本計算の条件

- N=100000、初期非observer100人、各点100回平均。SIRはI、SPIRはPから同時に開始。
- 元の保存済みER4/SF4/ER8/SF8と同じbinary・master seed20261029を使用。1種類につき固定graph1個。
- SIR mu=1。SPIR lambda比1:1/2:1、mu比1:1/2:1/3:1、mu1+mu2=2。無介入1辺感染確率Pを一致させる。
- P=0..0.99、0.01刻み。phi=0..0.9、0.1刻み。phi=1は非observer初期感染者を置けず、P=1は率の逆変換が発散するため除く。
- 検知の引き金Iも介入対象。モデル1は全隣人隔離、モデル2は独立50%隔離、モデル3は忠告ごとに受け手のhazard半減。自身は常に隔離。自己発症でも発動し、隔離・回復後も監視を継続。隔離P/Iも進行してR∞に入る。
- observer配置は元研究と同じphi別seed。phi=.1/.3/.5の既存配置を保持する。前の小規模相図のnested配置へは変更しない。
- 全78400条件/784万試行分。元のphi0/.1/.3/.5の28000条件をhash確認して再利用し、不足する50400条件/504万試行を追加する。

## 検証と現在地

出力先`out/phase_plane_original_n100000_20261104/`。実行`notebooks/original_scale_phase_plane.py`、作図`original_scale_phase_report.py`。Java driverは元runnerのクラス名とphi許可/反復リストだけを変えたもの。逆変換・感染kernel・seed規則は元と同じ。生成ソースと依存classをsnapshotし、他の作業によるclasspathの変更を隔離した。

小規模段階の独立CTMC/pilot成功を確認し、元のgraphの単純性・実測次数・別BFSのLCC、source/graph/raw hash、observer配置一致を再検証。その後N100000の別枠smoke168条件×3=504試行を確認。phi=.2/.9も検証し、既存phi=.3の72試行は生人数・時刻・seed・初期nodeまで完全再現した。smokeを100回平均へ混ぜていない。Gradle71件も成功。

2026-11-04 20:50頃に本計算へ移行。21:33時点で既存再利用28000条件＋新規5895条件まで進行。これは時点情報であり、必ずSTATUS.jsonとworker.logを読み直す。完了ではない。

計算は`caffeinate`付きで切り離して実行し、worker.pidとworker.logを保存。各条件のrawは原子的に保存し、完了条件を再利用して再開可能。検証失敗時はERROR.txtとSTATUSに記録して停止し、未検証PDFを上書きしない。

## PDF上書き

全条件の完了・raw会計/初期node/seed/換算/分母/graph/class/source検証後に図を作成する。

上書きするパスは次の2つ（相図PDFであり、別の97ページ再現PDFではない）。

- `out/phase_plane_sir_spir_20261104/P_phi_SIR_SPIR_report_ja.pdf`
- `out/phase_plane_sir_spir_20261104/P_phi_read_this_first_ja.pdf`

以前の小規模PDFとmetadataは新出力先の`previous_small_scale_pdfs/`へ保存済み。現在のPDFはまだ小規模版であり、本計算の完成成果として案内しない。待機中は旧出力先のORIGINAL_SCALE_PENDING.json、完成時は新出力先のPUBLISHED.jsonと旧出力先CURRENT_ORIGINAL_SCALE_ARTIFACTS.jsonが指す内容を読む。過去のsmall-study FINALIZED.jsonを、新しい本計算の完了根拠として扱わない。

図は平均R∞、大流行確率、条件付き規模、SPIR−SIR差、2種類の操作的な境界と感度、固定graph内100試行のpaired bootstrapを含む。graph間の不確かさは含まない。真の無限サイズの臨界点移動と同一視しない。
