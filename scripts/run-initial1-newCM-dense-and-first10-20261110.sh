#!/bin/bash
set -euo pipefail
NEWCM_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$NEWCM_ROOT"
NEWCM_OUT="$NEWCM_ROOT/out/initial1_newCM_denseP_and_first10_20261110"
export MPLCONFIGDIR="$NEWCM_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$NEWCM_OUT/python-cache"
export GRADLE_USER_HOME="$NEWCM_ROOT/.gradle-local"
if [[ "${1:-}" == "--worker" ]]; then
    .venv/bin/python -u "$NEWCM_OUT/study.py" "--job=${2:?job required}"
    exit 0
fi
.venv/bin/python -m py_compile "$NEWCM_OUT/study.py" "$NEWCM_OUT/render.py" "$NEWCM_OUT/first10_template.py"
./gradlew test --offline --no-daemon > "$NEWCM_OUT/gradle_tests.log" 2>&1
.venv/bin/python -u "$NEWCM_OUT/study.py" > "$NEWCM_OUT/preparation.log" 2>&1
.venv/bin/python - <<'PY'
from pathlib import Path
import subprocess,os,json
root=Path.cwd();base=root/'out/initial1_newCM_denseP_and_first10_20261110'
assert json.loads((base/'GATES_VERIFIED.json').read_text())['complete']
for job in ['dense','first10']:
    out=base/job;out.mkdir(exist_ok=True);pid=out/'worker.pid'
    if pid.exists():
        try:os.kill(int(pid.read_text()),0);print(job,'already active');continue
        except ProcessLookupError:pass
    with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
        p=subprocess.Popen(['/usr/bin/caffeinate','-is','/bin/bash',str(root/'scripts/run-initial1-newCM-dense-and-first10-20261110.sh'),'--worker',job],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
    pid.write_text(str(p.pid)+'\n');print('Started',job,'PID',p.pid)
PY
