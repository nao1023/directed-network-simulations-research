# Mac StudioでER研究を実行する手順

この手順は、元Macの `out/` や既存キャッシュを使わず、Mac Studio上でERグラフを生成し、シミュレーション・チェックポイント・CSV・PDFまで作成します。計算結果はGitHubへpushせず、Mac Studioの `results/mac-studio/` に保存します。

## Mac Studioで最初に一度だけ行うこと

1. Mac Studioに[GitHub Desktop](https://desktop.github.com/)をインストールし、リポジトリを作成したGitHubアカウントでサインインします。リポジトリは非公開です。
2. GitHub Desktopで **File → Clone Repository → URL** を開き、`https://github.com/nao1023/directed-network-simulations-research.git` を貼り付けてCloneします。保存先は初期設定のままで構いません。
3. macOSの「ターミナル」を開き、以下のコマンドを一行ずつ実行します。2行目は、GitHub Desktopが選んだ保存先に合わせてリポジトリの場所へ移動します（通常はこのまま使えます）。

   ```bash
   xcode-select --install
   brew install --cask temurin@21
   cd directed-network-simulations-research
   bash scripts/mac-studio/setup.sh
   ```

   HomebrewのJava 21パッケージは[temurin@21](https://formulae.brew.sh/cask/temurin@21)です。Homebrewがまだない場合は、先にHomebrewをセットアップします。GitHubが認証を求めたら、ブラウザでログインして認証します。

## 3件をMac Studioで実行する

```bash
bash scripts/mac-studio/run-selected.sh all
```

最初に3件すべてのpilotとworker一致確認を行い、1件でも不合格なら本計算には進みません。全pilot合格後、本計算を合計12 workerで開始します。割り当てはT–f図8、スケーリング3、Fig.2 1 workerです。14コアすべてをシミュレーションに割り当てず、macOS用に2コアを空けています。

一つだけ走らせる場合は、最後の `all` を `tf`、`fig2`、`scaling` のいずれかに変えます。その場合は12 workerを使います。

処理中はターミナルを閉じず、Mac Studioを電源につないだままにしてください。蓋を閉じると停止・スリープする機種構成があります。スクリプトは計算中のシステムスリープを抑止します。

## 進捗確認と再開

別のターミナルを開き、ログを確認します。

```bash
tail -f results/mac-studio/logs/tf-production.log
tail -f results/mac-studio/logs/scaling-production.log
tail -f results/mac-studio/logs/fig2-production.log
```

各計算条件が完了するたび `CELL complete` が記録されます。停止後に同じ起動コマンドをもう一度実行すると、完了済みチェックポイントのSHA-256を照合し、未完了の試行から続けます。SHAや試行数が合わないデータは再利用せず、エラーで止まります。

## 出力

- `results/mac-studio/tf/`: N=100,000のER T–fカラーマップ、3モデルの変動性ピーク線、SIR解析参照線
- `results/mac-studio/fig2/`: ER平均次数4/8、f=0.1/0.3、SIR/SPIRの大規模感染サイズ・確率・平均・変動性、非隔離感染数と総感染数の9ページPDF
- `results/mac-studio/scaling/`: 選択Tcでの通常感染サイズ分布と4サイズスケーリングPDF、分布CSV
- 各ジョブの `SETTINGS.json`, `PREDICTIONS.json`, `validation/PILOT_VERIFIED.json`, `RUN_STATUS.json`, `raw/`: 条件、予測、pilot検証、完了記録、グラフ・observer maskのhashと各試行結果

## 研究条件

- 共通モデル：保存した凍結イベント駆動Gillespie核、`QUARANTINE`。感染者Iの発症時に接触observerが検知し、observer自身とその1近傍を恒久隔離します。隔離された感染者もP→I・I→Rの時計は継続します。初期感染者はobserver以外から一様に1人選びます。感染率はP段階とI段階で同じです。
- `T` は感染確率ではなく、未隔離の1辺に対するSIR/SPIR transmissibilityです。SIRは `λ=T/(1−T)`、SPIRは `1−T=(μP/(μP+λ))(μI/(μI+λ))` を満たす率を用います。
- T–f：ER `p=4/(N−1)`、N=100,000、10独立グラフ、f=0〜0.9、粗いT 21点、各点100,000試行。大規模感染は操作的基準 `R>√N`。粗い変動性ピーク近傍を±0.04、0.01刻みで追加測定し、未測定補間点を実測値と表示しません。
- Fig.2：N=100,000、ER平均次数4/8、f=0.1/0.3。SIRはT=0〜0.99を0.01刻み、SPIRは同じ粗い格子と選択中心の±0.009、0.001刻みを測り、各点1,000試行。新たに生成したERグラフ各次数1個を全条件で共通使用します。以前の保存データを流用した結果とは区別した独立再計算です。
- スケーリング：ER平均次数4、SPIR public α=2（P→I率0.5、I→R率1）、f=0.1のTc=0.315、f=0.3のTc=0.46774583。N=10,000/20,000/40,000/80,000、それぞれ100独立グラフ、各グラフ・各fで10,000試行、各(N,f)合計100万試行。

T–fとFig.2では、グラフごとの集計値と全試行値を分けて保存します。スケーリングは通常の無条件分布 `P(S)` を出し、再スケーリングは横軸 `S/N^(2/3)`、縦軸 `S^(3/2)P(S)` です。選択Tcは有限サイズの解析用中心であり、無限系の臨界点と確定した値とは扱いません。

## Mac Studio以外から結果を取得する

raw出力は大きくなるためGitHubへcommitしません。完了後、必要なPDFだけをMac Studioの `results/mac-studio/` から共有フォルダや外付けドライブにコピーしてください。再現性記録を共有するときは、PDFとともに `SETTINGS.json`, `PREDICTIONS.json`, `RUN_STATUS.json`, graph audit、完了マーカーをコピーしてください。
