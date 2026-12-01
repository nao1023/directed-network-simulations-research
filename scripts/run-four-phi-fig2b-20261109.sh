#!/bin/bash
set -euo pipefail
FIG2_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$FIG2_ROOT"
FIG2_OUT="$FIG2_ROOT/out/phi_four_fig2b_dual_seed_20261109"
export MPLCONFIGDIR="$FIG2_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$FIG2_OUT/python-cache"
export GRADLE_USER_HOME="$FIG2_ROOT/.gradle-local"
mkdir -p "$FIG2_OUT"
if [[ "${1:-}" != "--worker" ]]; then
    .venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess
root=Path.cwd();out=root/'out/phi_four_fig2b_dual_seed_20261109';pid=out/'worker.pid'
if pid.exists():
    try:os.kill(int(pid.read_text()),0);print('four-phi dual-seed worker already active');raise SystemExit(0)
    except ProcessLookupError:pass
with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
    p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-four-phi-fig2b-20261109.sh'),'--worker'],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
pid.write_text(str(p.pid)+'\n');print('Started four-phi dual-seed worker PID',p.pid);print('Progress:',out/'PROGRESS.json')
PY
    exit 0
fi
while true; do
    if .venv/bin/python -m py_compile "$FIG2_OUT/worker.py" "$FIG2_OUT/render.py" && \
       ./gradlew test --offline --no-daemon > "$FIG2_OUT/gradle_tests.log" 2>&1 && \
       .venv/bin/python -u "$FIG2_OUT/worker.py"; then
        echo "FOUR-PHI DUAL-SEED FIG2B COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED. Computation stopped; waiting for workspace RESUME or STOP."
    while [[ ! -f "$FIG2_OUT/RESUME" ]]; do
        if [[ -f "$FIG2_OUT/STOP" ]]; then exit 1; fi
        sleep 15
    done
    mv "$FIG2_OUT/RESUME" "$FIG2_OUT/resume-consumed-$(date +%s)"
done
