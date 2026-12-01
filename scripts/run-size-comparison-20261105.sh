#!/bin/bash
# One approval covers offline tests, frozen local simulations, verification and plotting.
set -euo pipefail
SIZE_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$SIZE_ROOT"
if [[ "${1:-}" == "--er-followups" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-er-followups-20261113.sh"
fi
if [[ "${1:-}" == "--initial1-newCM-dense-first10" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-initial1-newCM-dense-and-first10-20261110.sh"
fi
if [[ "${1:-}" == "--critical-exponents-initial100" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-critical-exponents-initial100-20261110.sh"
fi
if [[ "${1:-}" == "--phi-sizes" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-size-phi-grid-20261105.sh"
fi
if [[ "${1:-}" == "--initial1-1000" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-initial1-r1000-20261106.sh"
fi
if [[ "${1:-}" == "--initial1-cm-1000" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-initial1-cm-r1000-20261106.sh"
fi
if [[ "${1:-}" == "--fig2b-four-phis" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-four-phi-fig2b-20261109.sh"
fi
if [[ "${1:-}" == "--initial100-sf-compare" ]]; then
    exec /bin/bash "$SIZE_ROOT/scripts/run-initial100-sf-comparison-20261110.sh"
fi
export MPLCONFIGDIR="$SIZE_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$SIZE_ROOT/out/size_comparison_phi01_20261105/python-cache"
export GRADLE_USER_HOME="$SIZE_ROOT/.gradle-local"
SIZE_OUT="$SIZE_ROOT/out/size_comparison_phi01_20261105"
mkdir -p "$SIZE_OUT"
if [[ "${1:-}" != "--worker" ]]; then
    .venv/bin/python - <<'PY'
from pathlib import Path
import subprocess,os
root=Path.cwd();out=root/'out/size_comparison_phi01_20261105';pid=out/'worker.pid'
if pid.exists():
    try:os.kill(int(pid.read_text()),0);print('Worker already running');raise SystemExit(0)
    except ProcessLookupError:pass
with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as source:
    process=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-size-comparison-20261105.sh'),'--worker'],cwd=root,stdin=source,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
pid.write_text(str(process.pid)+'\n');print('Started size-comparison worker PID',process.pid)
print('Progress:',out/'STATUS.json')
PY
    exit 0
fi
while true; do
    if .venv/bin/python -m py_compile "$SIZE_OUT/worker.py" && \
       ./gradlew test --offline --no-daemon > "$SIZE_OUT/gradle_tests.log" 2>&1 && \
       .venv/bin/python -u "$SIZE_OUT/worker.py"; then
        echo "SIZE COMPARISON COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED. Stopped; waiting for workspace RESUME, or STOP to exit."
    while [[ ! -f "$SIZE_OUT/RESUME" ]]; do
        if [[ -f "$SIZE_OUT/STOP" ]]; then exit 1; fi
        sleep 15
    done
    mv "$SIZE_OUT/RESUME" "$SIZE_OUT/resume-consumed-$(date +%s)"
done
