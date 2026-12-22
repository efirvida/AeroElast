#!/bin/bash
# L5 T92 (logs/l5_twoway/t92/README.md, hashed BEFORE any job): the OpenFAST runs of the style-0R chain.  Each run directory is a stored q0 deck with ONLY the blade file replaced (built by
# `tools/l5tw_t92_chain.py decks`); one serial OpenFAST process per run directory given as argument (relative to $SCRATCH/l5_twoway/t92/runs), run in parallel; same binary and command as T44 / T84 / T3.
#   sbatch --partition=sequana_cpu_dev --ntasks=7 --time=00:19:00 --job-name=t92_of_a scripts/slurm/l5_t92_of.sbatch $(scripts/aeroenv.sh python tools/l5tw_t92_chain.py runs A)
#   sbatch --partition=sequana_cpu     --ntasks=2 --time=01:30:00 --job-name=t92_of_b scripts/slurm/l5_t92_of.sbatch $(scripts/aeroenv.sh python tools/l5tw_t92_chain.py runs B)
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t92/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=3e74a42d5d319fde4a1afffe3d43f3e5885e0107ad54573a638e3ba0d7d533c6
echo "$README_SHA  logs/l5_twoway/t92/README.md" | sha256sum -c - || { echo "README of T92 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t92/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
ROOT=$SCRATCH/l5_twoway/t92/runs
BIN=$SCRATCH/conda-envs/openfast/bin/openfast
export OMP_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} T92 OpenFAST start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD); runs: $*"
[ "$#" -ge 1 ] || { echo "no run directory given"; exit 2; }
for n in "$@"; do
  d=$ROOT/$n
  [ -f "$d/run.fst" ] || { echo "missing deck $d"; exit 2; }
  [ -e "$d/run.out" ] && { echo "refusing to overwrite $d/run.out"; exit 2; }
done
pids=()
for n in "$@"; do
  d=$ROOT/$n
  ( cd "$d" && ulimit -t 3000 && s=$(date +%s) && nice "$BIN" run.fst > run.log 2>&1; r=$?; echo "openfast $n exit $r wall $(( $(date +%s) - s )) s $(date -Is)"; exit $r ) &
  pids+=($!)
done
rc=0
for i in "${!pids[@]}"; do wait "${pids[$i]}" || rc=1; done
for n in "$@"; do echo "== $n"; tail -n 3 "$ROOT/$n/run.log"; ls -la "$ROOT/$n/run.out"; done
echo "end $(date -Is)"
exit "$rc"
