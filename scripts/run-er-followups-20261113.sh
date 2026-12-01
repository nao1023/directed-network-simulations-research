#!/bin/bash
set -euo pipefail
ER_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ER_ROOT"
ER_OUT="$ER_ROOT/out/ER_followup_20261113"
export MPLCONFIGDIR="$ER_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$ER_OUT/python-cache"
export GRADLE_USER_HOME="$ER_ROOT/.gradle-local"
if [[ "${1:-}" == "--worker" ]]; then
    .venv/bin/python -u "$ER_OUT/worker.py" "--job=${2:?job required}"
    exit 0
fi
.venv/bin/python -m py_compile "$ER_OUT/worker.py" "$ER_OUT/render.py" "$ER_OUT/verify_data.py"
./gradlew test --offline --no-daemon > "$ER_OUT/gradle_tests.log" 2>&1
.venv/bin/python -u "$ER_OUT/worker.py" > "$ER_OUT/preparation.log" 2>&1
.venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess,json
root=Path.cwd();base=root/'out/ER_followup_20261113'
assert json.loads((base/'GATES_VERIFIED.json').read_text())['complete']
for job,folder in [('wide','ER4_phi005to040_wide_CCDF_20261113'),('sweep','ER6_ER8_ER10_SIR_SPIR_20261113')]:
    out=root/'out'/folder;out.mkdir(exist_ok=True);pid=out/'worker.pid'
    if (out/'COMPLETED.json').exists():print(job,'already complete');continue
    if pid.exists():
        try:os.kill(int(pid.read_text()),0);print(job,'already active');continue
        except ProcessLookupError:pass
    with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
        p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-er-followups-20261113.sh'),'--worker',job],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
    pid.write_text(str(p.pid)+'\n');print('Started',job,'PID',p.pid);print('Progress:',out/'PROGRESS.json')
PY
