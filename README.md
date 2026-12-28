# Fig. 6〜8 描画用引き継ぎ

Mac Studioで完了した論文図のPDFと再描画用データです。0付近に余白を加えた版を収録しています。再描画にはPython 3.10以上を使います。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python render.py
```

図を指定する場合は `python render.py 6 8` のように実行します。出力先は `figures/` です。

| 図 | 描画コード | 入力 |
| --- | --- | --- |
| 6 ERRGとSFNの閾値・大規模感染 | `plot.py` の `fig6` | `data/Fig6.summary.csv`。閾値一覧は `data/Fig6_thresholds.csv` |
| 7 SFNの次数別感染と隔離効果 | `plot.py` の `fig7` | `data/Fig7.arrays.npz`。分子・分母を確認できる表は `data/Fig7_degree_counts.csv` |
| 8 Gleeson型とValdez型の感染比較 | `plot.py` の `basic_panels` | `data/Fig8.summary.csv` |

元の集計では `f` と `T` は1,000倍、`alpha` は100倍の整数です。`alpha=0` はSIRです。各点の試行数は `trials` 列に入っています。図の説明、軸、色、凡例を変更する場合は `plot.py` を編集してください。

`provenance/` には計算計画、グラフ監査、実行設定、およびシミュレーションソースを収録しています。試行ごとの生データは対象外です。
