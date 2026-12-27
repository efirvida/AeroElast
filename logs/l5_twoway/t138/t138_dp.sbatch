#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t138/job-%x-%j.out
# L5 T138 item 3: the DT 0.01 rung of the style-0R reference (flexible and rigid deck, byte copies of
# $SCRATCH/l5_twoway/t92/runs/{flex_dt010/flex,rig_dt010/rigid}) run with the DOUBLE-precision OpenFAST
# binary. A control beside the closure: it replaces nothing and no reference value is re-derived from it.
#   sbatch --partition=sequana_cpu_dev --job-name=t138_dp logs/l5_twoway/t138/t138_dp.sbatch
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t138/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
ROOT=$SCRATCH/tmp/l5_t138/dp
BIN=$SCRATCH/openfast-5.0.0-dp/bin/openfast
export OMP_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} T138 dp start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD)"
md5sum "$BIN"
pids=()
for n in flex_dt010/flex rig_dt010/rigid; do
  d=$ROOT/$n
  [ -f "$d/run.fst" ] || { echo "missing deck $d"; exit 2; }
  [ -e "$d/run.out" ] && { echo "refusing to overwrite $d/run.out"; exit 2; }
  ( cd "$d" && ulimit -t 3000 && s=$(date +%s) && nice "$BIN" run.fst > run.log 2>&1; r=$?; echo "openfast $n exit $r wall $(( $(date +%s) - s )) s $(date -Is)"; exit $r ) &
  pids+=($!)
done
rc=0
for p in "${pids[@]}"; do wait "$p" || rc=1; done
for n in flex_dt010/flex rig_dt010/rigid; do echo "== $n"; grep -m1 Precision "$ROOT/$n/run.log"; tail -n 3 "$ROOT/$n/run.log"; ls -la "$ROOT/$n/run.out"; done
echo "end $(date -Is)"
exit "$rc"
