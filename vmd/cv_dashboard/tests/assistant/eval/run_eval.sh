#!/bin/bash
# Evaluate the AI assistant of the Dashboard (see README.md)
# Usage: ./run_eval.sh [system...]      (systems: dala gabaa; default: both)
# Environment: COLVARS_EVAL_MODELS (comma-separated, default qwen2.5-coder:7b),
# COLVARS_EVAL_RUNS (default 3), COLVARS_EVAL_CASES (glob pattern on case ids),
# COLVARS_EVAL_OUT (output directory, default eval_<date>), VMD (VMD executable)
# VMD needs a display (use xvfb-run without one).

cd "$(dirname "$0")" || exit 1
VMD=${VMD:-vmd}
# VMD's CUDA is not needed here: leave the GPU memory to the local models
export VMDNOCUDA=1
export COLVARS_EVAL_OUT=${COLVARS_EVAL_OUT:-$PWD/eval_$(date +%Y%m%d_%H%M%S)}
mkdir -p "$COLVARS_EVAL_OUT"
systems=${*:-dala gabaa}
for system in $systems; do
  echo "Evaluating on $system..."
  # VMD may crash on a generated configuration: start it again (the run is recorded as
  # failed, and the evaluation continues with the next one)
  for attempt in 1 2 3 4 5 6 7 8 9 10; do
    [ -f "$COLVARS_EVAL_OUT/finished_$system" ] && break
    COLVARS_EVAL_SYSTEM=$system "$VMD" -e run_eval.tcl < /dev/null >> "$COLVARS_EVAL_OUT/vmd_$system.log" 2>&1
  done
  grep '^EVAL ' "$COLVARS_EVAL_OUT/vmd_$system.log"
done
echo
tclsh summarize.tcl "$COLVARS_EVAL_OUT/results.tsv" | tee "$COLVARS_EVAL_OUT/summary.txt"
