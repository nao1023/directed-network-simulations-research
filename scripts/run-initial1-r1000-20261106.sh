#!/bin/bash
set -euo pipefail
THOUSAND_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$THOUSAND_ROOT"
THOUSAND_OUT="$THOUSAND_ROOT/out/initial1_r1000_legacy_20261106"
export MPLCONFIGDIR="$THOUSAND_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$THOUSAND_OUT/python-cache"
export GRADLE_USER_HOME="$THOUSAND_ROOT/.gradle-local"
mkdir -p "$THOUSAND_OUT"
if [[ "${1:-}" != "--worker" ]]; then
    .venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess
root=Path.cwd();out=root/'out/initial1_r1000_legacy_20261106';pid=out/'worker.pid'
if pid.exists():
    try:os.kill(int(pid.read_text()),0);print('1000-run worker already active');raise SystemExit(0)
    except ProcessLookupError:pass
with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
    p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-initial1-r1000-20261106.sh'),'--worker'],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
pid.write_text(str(p.pid)+'\n');print('Started initial1/1000-run worker PID',p.pid);print('Progress:',out/'PROGRESS.json')
PY
    exit 0
fi
while true; do
    if .venv/bin/python -m py_compile "$THOUSAND_OUT/worker.py" "$THOUSAND_OUT/render97.py" && \
       ./gradlew test --offline --no-daemon > "$THOUSAND_OUT/gradle_tests.log" 2>&1 && \
       .venv/bin/python -u "$THOUSAND_OUT/worker.py"; then
        echo "INITIAL1 R1000 PDF COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED. Computation stopped; waiting for workspace RESUME or STOP."
    while [[ ! -f "$THOUSAND_OUT/RESUME" ]]; do
        if [[ -f "$THOUSAND_OUT/STOP" ]]; then exit 1; fi
        sleep 15
    done
    mv "$THOUSAND_OUT/RESUME" "$THOUSAND_OUT/resume-consumed-$(date +%s)"
done
