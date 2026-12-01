#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."

if [[ "$(uname -s)" != "Darwin" ]]; then
  echo "このセットアップはmacOS向けです。" >&2
  exit 2
fi
if ! command -v java >/dev/null 2>&1; then
  echo "Java 21が必要です。Homebrewがある場合は brew install --cask temurin@21 を実行してください。" >&2
  exit 2
fi
if ! java -version 2>&1 | grep -q '21\.'; then
  echo "Java 21を選択してください。現在のJava:" >&2
  java -version >&2
  exit 2
fi
echo "Java 21を確認しました。研究用Javaコードをコンパイルします。"
./gradlew :app:classes
if ! command -v python3 >/dev/null 2>&1; then
  echo "PDF作成用のPython 3が必要です。Xcode Command Line Toolsを入れるか、Homebrewで python をインストールしてください。" >&2
  exit 2
fi
python3 -m venv .venv-mac-studio
.venv-mac-studio/bin/python -m pip install --upgrade pip
.venv-mac-studio/bin/python -m pip install -r requirements-mac-studio.txt
echo "準備完了です。計算データとPDFは results/mac-studio/ に保存されます。"
