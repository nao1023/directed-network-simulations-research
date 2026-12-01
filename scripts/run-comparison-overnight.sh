#!/bin/bash
# One approved entry point: offline Gradle tests, archived-data audit, staged simulations,
# verification and PDF publishing. No installations, network requests, or interactive prompts.
set -euo pipefail
TASK_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$TASK_ROOT"
TASK_OUT="$TASK_ROOT/out/overnight_sir_spir_20261030"
mkdir -p "$TASK_OUT"
export MPLCONFIGDIR=/private/tmp/sir-observer-mpl
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX=/private/tmp/sir-observer-python-cache
if [[ "${1:-}" != "--worker" ]]; then
    if [[ -f "$TASK_OUT/worker.pid" ]] && kill -0 "$(cat "$TASK_OUT/worker.pid")" 2>/dev/null; then
        echo "An overnight worker is already active: $(cat "$TASK_OUT/worker.pid")"
        exit 0
    fi
    .venv/bin/python - <<'PY'
from pathlib import Path
import subprocess
root=Path.cwd(); out=root/'out/overnight_sir_spir_20261030'
with (out/'worker.log').open('ab',buffering=0) as log, open('/dev/null','rb') as source:
    p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-comparison-overnight.sh'),'--worker'],
        cwd=root,stdin=source,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
(out/'worker.pid').write_text(str(p.pid)+'\n')
PY
    echo "Overnight worker started. PID=$(cat "$TASK_OUT/worker.pid")"
    echo "Progress: $TASK_OUT/STATUS.json"
    echo "Log: $TASK_OUT/worker.log"
    exit 0
fi
# Keep any recoverable failure within this one approved process. No calculations continue
# after a failed check. A workspace RESUME file permits a corrected build to restart,
# preserving completed stages and atomic point caches; a STOP file exits immediately.
while true; do
    if .venv/bin/python -m py_compile notebooks/overnight_comparison.py && \
       ./gradlew --offline test > "$TASK_OUT/gradle_tests.log" 2>&1 && \
       .venv/bin/python -c 'import json, pathlib, xml.etree.ElementTree as E; p=pathlib.Path("out/overnight_sir_spir_20261030"); r=[E.parse(x).getroot().attrib for x in pathlib.Path("app/build/test-results/test").glob("TEST-*.xml")]; d={k:sum(int(x.get(k,0)) for x in r) for k in ["tests","failures","errors","skipped"]}; assert d["failures"]==d["errors"]==0; (p/"test_verification.json").write_text(json.dumps(d,indent=2)+"\n"); print(d)' && \
       .venv/bin/python notebooks/overnight_comparison.py; then
        echo "ALL STAGES COMPLETE"
        exit 0
    fi
    echo "CHECK FAILED. Calculations stopped; see ERROR.txt or gradle_tests.log. Waiting for an explicit local RESUME file."
    .venv/bin/python -c 'import json, pathlib, datetime; p=pathlib.Path("out/overnight_sir_spir_20261030/STATUS.json"); d=json.loads(p.read_text()) if p.exists() else {}; d.update(stage="failed_waiting_for_resume", updated_at=datetime.datetime.now().astimezone().isoformat()); p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+"\n")'
    while [[ ! -f "$TASK_OUT/RESUME" ]]; do
        if [[ -f "$TASK_OUT/STOP" ]]; then echo "Stopped by workspace STOP file"; exit 1; fi
        sleep 15
    done
    mv "$TASK_OUT/RESUME" "$TASK_OUT/resume-consumed-$(date +%s)"
done
