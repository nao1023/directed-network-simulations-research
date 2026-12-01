# 教授の提案：βの直接fitより先に感染規模の累積分布を確認（2026-11-09）

教授の指摘をユーザーが共有：臨界指数は観測量ごとにあり相互に関係する。Pcが曖昧な段階で指数変化の兆候を調べるには、まず感染規模の累積分布、Watanabe–Hasegawa Fig.2(b)と同じ観測量を見る。今後の解析の順番はこの提案を優先する。先に全平均Rのbetaを強くfitする方針に戻さない。

## 観測量と意味

各試行の最終感染人数をS、割合をs=S/Nとし、`Pi(s)=Pr(Rinf>=s)`を描く。全試行を分母とし、早期終息も含める。通常のCDFであるPr(Rinf<=s)と向きが異なる。平均R対Pの図とも別物。元のランダムseed試行の分布をそのまま集計し、追加のSによる重み付けをしない。

Fig.2(b)では`Pi(s)~s^(2-tau)`、ERの基準はtau=5/2、従ってlog–log傾きは-1/2。[公開本文のFig.2とIV節](https://arxiv.org/pdf/2112.06589)。傾きそのものはbetaではない。

単純な無向percolationの関係を自分で整理すると、clusterの個数密度n_S~S^-tauに対し、一様に1nodeを選ぶseedは大きなclusterにS倍入りやすい。そのため試行ごとの感染規模分布はpi_S∝S*n_S~S^(1-tau)、上側累積はS^(2-tau)。初期100人・複数clusterの合計へこの一人seedの式をそのまま使わない。また、observerというタイプに条件を付けたseedや時間依存隔離に、この静的cluster解釈が成立するかは検証対象。通常の無向percolationのスケーリングではbeta=(tau-2)/sigmaなどがあるが、tau単独からbetaは決まらず、現行モデルで同じ関係が成り立つとも先取りしない。

Pcより下は大きな感染規模への尾が速く減衰、臨界近傍は広い範囲のべき的な尾、上は大流行と早期終息の分離から肩/平坦部が生じ得る。有限試行・有限Nの丸まりもある。各phiでPを走査して近傍を探し、Nを増やしてべき的範囲が伸びるか確認する。異なるphiを同一Pで比較しただけの傾き差を、新しい臨界指数と呼ばない。

## 既存の検証済み1000回データを再集計

出力：[SPIRの確認図](../../out/observer_outbreak_ccdf_20261109/SPIR_CCDF_selected.png)、[SIRの確認図](../../out/observer_outbreak_ccdf_20261109/SIR_CCDF_selected.png)、[全21点・8条件の図](../../out/observer_outbreak_ccdf_20261109/ER4_all21P_CCDF_atlas.png)。

sourceは`out/initial1_r1000_legacy_20261106/`の完了・全raw検証済みcoarse stage。全28000条件の1000回版が完成したという意味ではない。ER4、N100000、初期1人、各1000回、SIR/SPIR、phi0/.1/.3/.5、等lambda/等mu1=mu2=1、phi>0は引き金I包含のモデル1。21P×2モデル×4phi=168条件、168000既存outcomes。新規感染simulationは0。

固定ER4 graphの実測平均次数4.00076。source graph hashと選択した全168rawのhashを検証。各rawの1000行・run0..999・一意seed・人数収支・平均、CCDFの単調性・整数tail countを検算。discrete survival identityでCCDFから再構成した平均人数がraw平均と一致することも検算。新しい模型のpilotや新規本計算ではない。

選択図の3Pは、既存の操作的指標Pr(R>=.01)が初めて.01以上になるcoarse点と前後各1点を選んだもの。これは探索用の表示規則であり、中央をPcと推定したものではない。crossしないSIR phi.3/.5ではP=.50,.75,.99を固定採用。傾きに合わせて都合よく選んでいない。全21点の図も保存した。

| SPIR phi | 表示したP | 次の細分探索候補（Pc確定値ではない） |
|---:|---|---|
|0|.20,.25,.30|.25周辺の基準確認|
|.1|.30,.35,.40|.30〜.35周辺|
|.3|.50,.55,.60|.50〜.55周辺|
|.5|.65,.70,.75|.65〜.70周辺|

図の灰色破線は振幅任意の傾き-1/2ガイドで、fit結果ではない。帯は各thresholdでの95% Wilson区間であり、曲線全体同時区間・graph間不確かさではない。1つのgraph/maskで、Pi=.001は1回に対応する。細い尾の傾きを1000回だけで強く主張しない。SIR/SPIRのseedは非observer限定。Nやseed政策を変えた分布を無記載で混合しない。

元rawの数値を変更せず、slope補正・smoothing・大流行だけの抽出・tailの切り捨てfitは行っていない。tau/beta/Pcの数値fitは未実施。現在の図でphi大の指数が変わったという結論は出せない。

コード・生のtail counts・hashと検証：[出力フォルダ](../../out/observer_outbreak_ccdf_20261109/)、`analyze.py`、`ccdf_counts.csv`、`condition_summary.csv`、`raw_provenance.json`、`analysis_spec_before_plots.json`、`VERIFIED.json`。全3画像を描画し、SPIRとSIRの選択図を目視確認した。

## 次の順序

1. この全試行CCDFで各phiの探索範囲を絞る。
2. 細かいPと複数N・独立graphを用意する計画を立てる。新productionは事前予想・コード/graph検証・pilotを経てから。既存workerは今回改変していない。
3. 候補曲線のべき的範囲、尾の標本数、Pを変えた曲がり方、N依存性を比較する。log–logで最も直線らしい1本を選ぶだけで指数を確定しない。
4. 十分な範囲が得られたら、分布指数とcutoffのスケーリングを誤差付きで調べ、betaとの関係を理論・数値の両方で検証する。

関連：[教授の仮説の解釈](CRITICAL_EXPONENT_INTERPRETATION_20261107.md)、[Watanabe–Hasegawa論文](WATANABE_HASEGAWA_MASK_2022_READING_20261109.md)。
