# Mac Studio向け指定ERジョブ

指定されたT–f相図、ER Fig.2形式比較、選択Tc感染サイズ分布スケーリングの3件を、元Macの `out/` やキャッシュを参照せず実行するコードをこのリポジトリに追加しました。新しいMac StudioではERグラフとobserver配置から作り直し、試行結果・集計・PDFまで生成します。

## 現在のMacに残っている以前の計算記録

- ER T–f相図はN=10,000の完了記録がありました。N=100,000は別の新規計算です。
- ER Fig.2形式のN=100,000比較は2026-11-24に完了し、元Macで検証済みPDFがあります。今回のMac Studio実行は、その結果ファイルを転送するのではなく、独立グラフから再計算する設定です。
- 選択Tcの「100万サンプル」計算は2026-12-01にPython行形式エラーで停止しました。今回のJavaドライバで入力から再生成し、同じ100万試行/各(N,f)の設計を実行します。

## Mac Studioでの実行

初回セットアップと3件一括起動は[Mac Studio実行手順](mac-studio/README.md)を参照してください。要点は次の2コマンドです。

```bash
bash scripts/mac-studio/setup.sh
bash scripts/mac-studio/run-selected.sh all
```

全3件のpilot・小規模参照監査・worker出力一致が先に通らない場合、本計算を始めません。合格後は14コア中12 workerを使い、T–f 8、スケーリング3、Fig.2 1に分けて並行実行します。結果は `results/mac-studio/` に保存し、GitHubへcommitしません。

コードを更新した状態で過去データを再利用しようとすると、ソースfingerprintが一致せず停止します。異なるコード版の試行結果を混ぜないためのチェックです。
