#!/bin/bash
set -euo pipefail
SF100_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$SF100_ROOT"
export MPLCONFIGDIR="$SF100_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export GRADLE_USER_HOME="$SF100_ROOT/.gradle-local"
if [[ "${1:-}" != "--worker" ]]; then
    ./gradlew test --offline --no-daemon > "$SF100_ROOT/out/initial100_r1000_legacy_20261110/gradle_tests.log" 2>&1
    cp "$SF100_ROOT/out/initial100_r1000_legacy_20261110/gradle_tests.log" "$SF100_ROOT/out/initial100_r1000_cm_20261110/gradle_tests.log"
    .venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess
root=Path.cwd()
for kind in ['legacy','cm']:
    out=root/f'out/initial100_r1000_{kind}_20261110';pidfile=out/'worker.pid'
    if pidfile.exists():
        try:os.kill(int(pidfile.read_text()),0);print(kind,'already running');continue
        except ProcessLookupError:pass
    with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
        p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-initial100-sf-comparison-20261110.sh'),'--worker',kind],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
    pidfile.write_text(str(p.pid)+'\n');print('Started initial100',kind,'worker PID',p.pid);print('Progress:',out/'PROGRESS.json')
PY
    exit 0
fi
case "${2:-}" in
    legacy|cm) SF100_KIND="$2" ;;
    *) echo "Expected worker kind legacy or cm"; exit 2 ;;
esac
SF100_OUT="$SF100_ROOT/out/initial100_r1000_${SF100_KIND}_20261110"
export PYTHONPYCACHEPREFIX="$SF100_OUT/python-cache"
while true; do
    if .venv/bin/python -m py_compile "$SF100_OUT/worker.py" "$SF100_OUT/render97.py" && \
       .venv/bin/python -u "$SF100_OUT/worker.py"; then
        echo "INITIAL100 $SF100_KIND SF COMPARISON COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED. Stopped; waiting for workspace RESUME or STOP."
    while [[ ! -f "$SF100_OUT/RESUME" ]]; do
        if [[ -f "$SF100_OUT/STOP" ]]; then exit 1; fi
        sleep 15
    done
    mv "$SF100_OUT/RESUME" "$SF100_OUT/resume-consumed-$(date +%s)"
done
