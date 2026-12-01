#!/usr/bin/env bash
set -euo pipefail
project_dir="$(cd "$(dirname "$0")/.." && pwd)"
cd "$project_dir"
export MPLCONFIGDIR="$project_dir/.cache/matplotlib"
if [[ -d "/opt/homebrew/opt/openjdk@21/libexec/openjdk.jdk/Contents/Home" ]]; then
    export JAVA_HOME="/opt/homebrew/opt/openjdk@21/libexec/openjdk.jdk/Contents/Home"
    export PATH="/opt/homebrew/opt/openjdk@21/bin:$PATH"
fi
./gradlew :app:runSPIRExperiment --args="--config=config/spir-small.properties"
.venv/bin/python notebooks/plot_spir_figures.py \
  --phi-summary out/spir-small/phi_sweep_summary.csv \
  --lambda-summary out/spir-small/lambda_sweep_summary.csv \
  --alpha-summary out/spir-small/alpha_sweep_summary.csv \
  --output-dir out/spir-small/figures
