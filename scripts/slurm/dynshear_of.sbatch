#!/bin/bash
# OpenFAST runs of the shear study (logs/dyn_shear/PRESET.md), decks from tools/dynshear_decks.py; one serial process per run.
#   sbatch --partition=sequana_cpu_dev --ntasks=10 --time=20 scripts/slurm/dynshear_of.sbatch
#SBATCH --job-name=dynshear_of
#SBATCH --output=logs/dyn_shear/of-%j.out
set -uo pipefail
ROOT=$SCRATCH/dyn_shear/of; BIN=$SCRATCH/conda-envs/openfast/bin/openfast; export OMP_NUM_THREADS=1
rc=0; pids=()
for d in "$ROOT"/*/deck; do
  [ -s "$d/run.out" ] && { echo "$d has run.out, skipped"; continue; }
  ( cd "$d" && s=$(date +%s); "$BIN" run.fst > run.log 2>&1; r=$?; echo "$d exit $r wall $(( $(date +%s) - s )) s"; exit $r ) & pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || rc=1; done
exit $rc
