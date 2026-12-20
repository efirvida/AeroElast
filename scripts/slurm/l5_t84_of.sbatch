#!/bin/bash
# L5 T84 step 3(b) (README sections 3 and 8): the OpenFAST q0 flexible runs on the corrected blade (decks made by `tools/l5tw_t84_of.py decks --tag style0`, only the blade file differs from q0's).
# One serial OpenFAST process per DT directory given as argument, run in parallel; same binary and command as q0 (`openfast run.fst > run.log`, tools/l5tw_t44_steady_twin.py:668).
#   sbatch --partition=sequana_cpu_dev --ntasks=3 --time=00:19:00 --job-name=t84_of_a scripts/slurm/l5_t84_of.sbatch ref_dt010 ref_dt005 ref_dt0025
#   sbatch --partition=sequana_cpu     --ntasks=1 --time=01:00:00 --job-name=t84_of_b scripts/slurm/l5_t84_of.sbatch ref_dt00125
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t84/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t84/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
ROOT=$SCRATCH/l5_twoway/t84/style0
BIN=$SCRATCH/conda-envs/openfast/bin/openfast
export OMP_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} T84 OpenFAST start $(date -Is); tree $(git rev-parse --short HEAD); dirs: $*"
[ "$#" -ge 1 ] || { echo "no run directory given"; exit 2; }
pids=(); names=()
for n in "$@"; do
  d=$ROOT/$n/flex
  [ -f "$d/run.fst" ] || { echo "missing deck $d"; exit 2; }
  [ -e "$d/run.out" ] && { echo "refusing to overwrite $d/run.out"; exit 2; }
  ( cd "$d" && ulimit -t 3000 && nice "$BIN" run.fst > run.log 2>&1; r=$?; echo "openfast $n exit $r $(date -Is)"; exit $r ) &
  pids+=($!); names+=("$n")
done
rc=0
for i in "${!pids[@]}"; do wait "${pids[$i]}" || rc=1; done
for n in "$@"; do echo "== $n"; tail -n 8 "$ROOT/$n/flex/run.log"; ls -la "$ROOT/$n/flex/run.out"; done
echo "end $(date -Is)"
exit "$rc"
