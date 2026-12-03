#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
if [[ "$(uname -s)" == Darwin && -z "${MAC_STUDIO_ER_AWAKE:-}" ]]; then
  export MAC_STUDIO_ER_AWAKE=1
  exec /usr/bin/caffeinate -is bash "$0" "$@"
fi
if [[ "$(uname -s)" != Darwin ]]; then
  echo "Run this on the Mac Studio." >&2
  exit 2
fi
export MAC_STUDIO_ER_OUTPUT="$PWD/results/mac-studio-er-v2"
python=".venv-mac-studio/bin/python"
if [[ ! -x "$python" ]] || ! "$python" -c 'import matplotlib, numpy'; then
  echo "Run bash scripts/mac-studio/setup.sh first." >&2
  exit 2
fi
if [[ -x /usr/libexec/java_home ]]; then
  JAVA_HOME="$(/usr/libexec/java_home -v 21)"
  export JAVA_HOME
  export PATH="$JAVA_HOME/bin:$PATH"
fi
workers="${MAC_STUDIO_ER_WORKERS:-$(/usr/sbin/sysctl -n hw.logicalcpu)}"
case "$workers" in ''|*[!0-9]*) exit 2 ;; esac
if (( workers > 14 )); then workers=14; fi
if (( workers < 1 )); then exit 2; fi
./gradlew :app:classes
logs="$MAC_STUDIO_ER_OUTPUT/logs"
mkdir -p "$logs"
case "${1:-all}" in
  all) jobs=(fig2 tf scaling) ;;
  fig2|tf|scaling) jobs=("$1") ;;
  *) echo "Expected all, fig2, tf, or scaling." >&2; exit 2 ;;
esac
for job in "${jobs[@]}"; do
  echo "Starting $job with $workers workers"
  for stage in pilot production; do
    log="$logs/$job-$stage.log"
    java -Xms128m -Xmx3g -cp app/build/classes/java/main observermodel.macstudio.MacStudioERJobs \
      --job="$job" --stage="$stage" --workers="$workers" --output="$MAC_STUDIO_ER_OUTPUT" >"$log" 2>&1 ||
      { tail -30 "$log" >&2; exit 1; }
  done
  "$python" scripts/mac-studio/render_reports.py "$job"
done
