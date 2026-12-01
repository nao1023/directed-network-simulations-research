#!/usr/bin/env bash
# Run a long research job with a bounded worker count and job-scoped sleep inhibition.
set -euo pipefail
if [[ $# -eq 0 ]]; then
    echo 'Usage: RESEARCH_PARALLELISM=2 bash scripts/run-research-job.sh COMMAND [ARGS...]' >&2
    exit 2
fi
task_threads="${RESEARCH_PARALLELISM:-2}"
case "$task_threads" in
    [1-8]) ;;
    *) echo 'RESEARCH_PARALLELISM must be an integer from 1 to 8.' >&2; exit 2 ;;
esac
export RESEARCH_PARALLELISM="$task_threads"
if [[ "$(uname -s)" == Darwin ]] && [[ -x /usr/bin/caffeinate ]]; then
    exec /usr/bin/caffeinate -is "$@"
fi
exec "$@"
