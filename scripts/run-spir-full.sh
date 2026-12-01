#!/usr/bin/env bash
set -euo pipefail
project_dir="$(cd "$(dirname "$0")/.." && pwd)"
cd "$project_dir"
if [[ -d "/opt/homebrew/opt/openjdk@21/libexec/openjdk.jdk/Contents/Home" ]]; then
    export JAVA_HOME="/opt/homebrew/opt/openjdk@21/libexec/openjdk.jdk/Contents/Home"
    export PATH="/opt/homebrew/opt/openjdk@21/bin:$PATH"
fi

./gradlew :app:runSPIRExperiment --args="--config=config/spir-n1000000.properties"

export MPLCONFIGDIR="$project_dir/.cache/matplotlib"
export XDG_CACHE_HOME="$project_dir/.cache"
mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME/fontconfig"
.venv/bin/python notebooks/plot_spir_figures.py \
  --phi-summary out/spir-n1000000/phi_sweep_summary.csv \
  --lambda-summary out/spir-n1000000/lambda_sweep_summary.csv \
  --alpha-summary out/spir-n1000000/alpha_sweep_summary.csv \
  --output-dir out/spir-n1000000/figures
