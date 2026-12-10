Mac Studioの研究結果（2026-12-10）

er-scaling/ には、ERの100万試行ずつのスケーリングPDF、整数度数CSV、
設定と完了記録があります。累積分布は度数CSVから再計算できます。
degree10/ には、平均次数10の4ネットワーク比較の集計CSV、PDF5本、
グラフ統計、giant UCの集計、実験条件と完了記録があります。

Python環境で numpy と matplotlib をインストールするには
  python3 -m pip install numpy matplotlib
を実行します。このフォルダから次のコマンドで、PDFを別名で再作図できます。
  python3 er-scaling/plot_ccdf.py ER_CCDF_replot.pdf
  python3 degree10/plot.py degree10_replot

試行単位のrawデータとグラフ本体はMac Studioの元の出力に保存されています。
観測点ごとの集計を使って図を変更したり、累積分布を再計算したりできます。
degree10のグラフごとの閾値を再集計するには試行単位の元データが必要です。
