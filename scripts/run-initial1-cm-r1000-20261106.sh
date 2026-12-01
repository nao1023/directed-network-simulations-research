#!/bin/bash
set -euo pipefail
CM97_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$CM97_ROOT"
CM97_OUT="$CM97_ROOT/out/initial1_r1000_cm_20261106"
export MPLCONFIGDIR="$CM97_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$CM97_OUT/python-cache"
export GRADLE_USER_HOME="$CM97_ROOT/.gradle-local"
mkdir -p "$CM97_OUT"
if [[ "${1:-}" != "--worker" ]]; then
    .venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess
root=Path.cwd();out=root/'out/initial1_r1000_cm_20261106';pid=out/'worker.pid'
if pid.exists():
    try:os.kill(int(pid.read_text()),0);print('CM/1000-run worker already active');raise SystemExit(0)
    except ProcessLookupError:pass
with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
    p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-initial1-cm-r1000-20261106.sh'),'--worker'],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
pid.write_text(str(p.pid)+'\n');print('Started initial1/CM/1000-run worker PID',p.pid);print('Progress:',out/'PROGRESS.json')
PY
    exit 0
fi
while true; do
    if .venv/bin/python -m py_compile "$CM97_OUT/worker.py" "$CM97_OUT/graph_audit.py" "$CM97_OUT/render97.py" "$CM97_OUT/compare.py" && \
       ./gradlew test --offline --no-daemon > "$CM97_OUT/gradle_tests.log" 2>&1 && \
       .venv/bin/python -u "$CM97_OUT/worker.py"; then
        echo "INITIAL1 CM R1000 PDF COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED. Computation stopped; waiting for workspace RESUME or STOP."
    while [[ ! -f "$CM97_OUT/RESUME" ]]; do
        if [[ -f "$CM97_OUT/STOP" ]]; then exit 1; fi
        sleep 15
    done
    mv "$CM97_OUT/RESUME" "$CM97_OUT/resume-consumed-$(date +%s)"
done
