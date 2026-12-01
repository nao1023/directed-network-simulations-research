#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."

if [[ "$(uname -s)" == "Darwin" && -z "${MAC_STUDIO_CAFFEINATED:-}" && -x /usr/bin/caffeinate ]]; then
  export MAC_STUDIO_CAFFEINATED=1
  exec /usr/bin/caffeinate -is "$0" "$@"
fi

selection="${1:-all}"
case "$selection" in all|tf|fig2|scaling) ;; *) echo "使い方: $0 [all|tf|fig2|scaling]" >&2; exit 2 ;; esac
if [[ "$(uname -s)" != "Darwin" ]]; then echo "Mac Studio (macOS)上で実行してください。" >&2; exit 2; fi
if ! command -v java >/dev/null 2>&1 || ! java -version 2>&1 | grep -q '21\.'; then
  echo "先に bash scripts/mac-studio/setup.sh を実行し、Java 21を選択してください。" >&2
  exit 2
fi

./gradlew :app:classes
mkdir -p results/mac-studio/logs
CP="app/build/classes/java/main"
MAIN="observermodel.macstudio.MacStudioERJobs"
run_job() { java -Xms128m -Xmx3g -cp "$CP" "$MAIN" --job="$1" --stage="$2" --workers="$3" --output=results/mac-studio; }

if [[ "$selection" == "all" ]]; then jobs=(tf fig2 scaling); else jobs=("$selection"); fi
echo "検証試行を先に実施します。ここでは本番結果を生成しません。"
for job in "${jobs[@]}"; do
  echo "Pilot: $job"
  case "$selection:$job" in
    all:tf) pilot_workers=8 ;;
    all:scaling) pilot_workers=3 ;;
    all:fig2) pilot_workers=1 ;;
    *) pilot_workers=12 ;;
  esac
  run_job "$job" pilot "$pilot_workers" >"results/mac-studio/logs/${job}-pilot.log" 2>&1 || {
    echo "Pilotが失敗しました。results/mac-studio/logs/${job}-pilot.log を確認してください。本番計算は開始していません。" >&2
    exit 1
  }
done

if [[ "$selection" == "all" ]]; then
  echo "3件のpilotが通りました。本番を合計12 worker (T-f=8, scaling=3, Fig.2=1)で開始します。"
  run_job tf production 8 >results/mac-studio/logs/tf-production.log 2>&1 & p_tf=$!
  run_job scaling production 3 >results/mac-studio/logs/scaling-production.log 2>&1 & p_scaling=$!
  run_job fig2 production 1 >results/mac-studio/logs/fig2-production.log 2>&1 & p_fig2=$!
  failed=0
  wait "$p_tf" || failed=1
  wait "$p_scaling" || failed=1
  wait "$p_fig2" || failed=1
  if [[ "$failed" -ne 0 ]]; then echo "一部ジョブが停止しました。再実行すると検証済みcheckpointから続きます。ログ: results/mac-studio/logs/" >&2; exit 1; fi
else
  echo "本番を開始します: $selection (12 workers)"
  run_job "$selection" production 12 >"results/mac-studio/logs/${selection}-production.log" 2>&1
fi

if [[ ! -x .venv-mac-studio/bin/python ]]; then
  echo "計算は完了しましたがPDF用Python環境がありません。bash scripts/mac-studio/setup.sh を実行してください。" >&2
  exit 1
fi
.venv-mac-studio/bin/python scripts/mac-studio/render_reports.py "$selection"
echo "計算が完了しました。結果は results/mac-studio/ にあります。"
echo "進捗ログ: results/mac-studio/logs/"
