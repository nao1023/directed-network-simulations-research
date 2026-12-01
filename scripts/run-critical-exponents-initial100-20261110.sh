#!/bin/bash
set -euo pipefail
EXP_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$EXP_ROOT"
EXP_OUT="$EXP_ROOT/out/critical_exponents_initial100_legacy_20261110"
export MPLCONFIGDIR="$EXP_ROOT/.matplotlib-cache"
export PYTHONUNBUFFERED=1
export PYTHONPYCACHEPREFIX="$EXP_OUT/python-cache"
export GRADLE_USER_HOME="$EXP_ROOT/.gradle-local"
if [[ "${1:-}" != "--worker" ]]; then
    .venv/bin/python - <<'PY'
from pathlib import Path
import os,subprocess
root=Path.cwd();out=root/'out/critical_exponents_initial100_legacy_20261110';pid=out/'worker.pid'
if pid.exists():
    try:os.kill(int(pid.read_text()),0);print('Exponent worker already active');raise SystemExit(0)
    except ProcessLookupError:pass
with (out/'worker.log').open('ab',buffering=0) as log,open('/dev/null','rb') as src:
    p=subprocess.Popen(['/usr/bin/caffeinate','-is','/usr/bin/nice','-n','10','/bin/bash',str(root/'scripts/run-critical-exponents-initial100-20261110.sh'),'--worker'],cwd=root,stdin=src,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True)
pid.write_text(str(p.pid)+'\n');print('Started focused exponent worker PID',p.pid)
print('Plan:',out/'PLAN.md');print('Status:',out/'STATUS.json')
PY
    exit 0
fi
.venv/bin/python -m py_compile "$EXP_OUT/worker.py" "$EXP_OUT/analysis.py"
./gradlew test --offline --no-daemon > "$EXP_OUT/gradle_tests.log" 2>&1
.venv/bin/python -u "$EXP_OUT/worker.py"
