#!/usr/bin/env bash
set -euo pipefail

# リポジトリのどこから呼んでも、相対パスが正しく解決されるようにする。
project_dir="$(cd "$(dirname "$0")/.." && pwd)"
cd "$project_dir"

# matplotlib/fontconfig のキャッシュもプロジェクト内に置き、権限制限下でも動かす。
export MPLCONFIGDIR="$project_dir/.cache/matplotlib"
export XDG_CACHE_HOME="$project_dir/.cache"
mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME/fontconfig"

# 第1引数を入力CSV、第2引数を出力画像として使う（省略時は標準パス）。
input_path="${1:-out/sirq/timeseries.csv}"
output_path="${2:-out/sirq/timeseries.png}"

# セットアップ済みならプロジェクト専用環境を使い、なければ通常の Python を使う。
python_command="python3"
if [[ -x ".venv/bin/python" ]]; then
    python_command=".venv/bin/python"
fi
"$python_command" notebooks/plot_sirq.py "$input_path" --output "$output_path"
