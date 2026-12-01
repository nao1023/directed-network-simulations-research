#!/bin/bash
# Local, offline size/phi extension; complete pipeline in one detached worker.
set -euo pipefail
PHI_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PHI_ROOT"
PHI_OUT="$PHI_ROOT/out/size_phi_grid_20261105"
export MPLCONFIGDIR="$PHI_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$PHI_OUT/python-cache"
export GRADLE_USER_HOME="$PHI_ROOT/.gradle-local"
mkdir -p "$PHI_OUT"
if [[ "${1:-}" != "--worker" ]]; then
    .venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess
root=Path.cwd();out=root/'out/size_phi_grid_20261105';pid=out/'worker.pid'
if pid.exists():
    try:os.kill(int(pid.read_text()),0);print('Phi-size worker already running');raise SystemExit(0)
    except ProcessLookupError:pass
with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as source:
    child=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-size-phi-grid-20261105.sh'),'--worker'],cwd=root,stdin=source,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
pid.write_text(str(child.pid)+'\n');print('Started phi-size worker PID',child.pid)
print('Progress:',out/'STATUS.json')
PY
    exit 0
fi
while true; do
    if .venv/bin/python -m py_compile "$PHI_OUT/worker.py" "$PHI_OUT/size_base.py" && \
       ./gradlew test --offline --no-daemon > "$PHI_OUT/gradle_tests.log" 2>&1 && \
       .venv/bin/python -u "$PHI_OUT/worker.py"; then
        echo "PHI SIZE COMPARISON COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED; computation stopped. Waiting for workspace RESUME or STOP."
    while [[ ! -f "$PHI_OUT/RESUME" ]]; do
        if [[ -f "$PHI_OUT/STOP" ]]; then exit 1; fi
        sleep 15
    done
    mv "$PHI_OUT/RESUME" "$PHI_OUT/resume-consumed-$(date +%s)"
done
