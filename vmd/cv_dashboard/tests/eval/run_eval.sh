#!/bin/bash
# Evaluate the AI assistant of the Dashboard with local Ollama models (see README.md)
# Usage: ./run_eval.sh [system...]      (systems: dala gabaa; default: both)
# Environment: COLVARS_EVAL_MODELS (comma-separated, default qwen2.5-coder:7b),
# COLVARS_EVAL_RUNS (default 3), COLVARS_EVAL_CASES (glob pattern on case ids),
# COLVARS_EVAL_OUT (output directory, default eval_<date>), VMD (VMD executable)
# VMD needs a display (use xvfb-run without one).

cd "$(dirname "$0")" || exit 1
VMD=${VMD:-vmd}
export COLVARS_EVAL_OUT=${COLVARS_EVAL_OUT:-$PWD/eval_$(date +%Y%m%d_%H%M%S)}
mkdir -p "$COLVARS_EVAL_OUT"
systems=${*:-dala gabaa}
for system in $systems; do
  echo "Evaluating on $system..."
  COLVARS_EVAL_SYSTEM=$system "$VMD" -e run_eval.tcl < /dev/null > "$COLVARS_EVAL_OUT/vmd_$system.log" 2>&1
  grep '^EVAL ' "$COLVARS_EVAL_OUT/vmd_$system.log"
done
echo
tclsh summarize.tcl "$COLVARS_EVAL_OUT/results.tsv" | tee "$COLVARS_EVAL_OUT/summary.txt"
