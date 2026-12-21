#!/bin/bash
# sonata-style0-adoption T3 (logs/sonata_style0/t3/README.md, written and hashed BEFORE any job): the OpenFAST runs of C02 (rigid ladder on the adopted blade), C03 (the stored DT 0.01 references)
# and the declared X1 / K0 / K1 runs. One serial OpenFAST process per run directory given as argument (relative to $SCRATCH/tmp/sonata_style0/t3/runs), run in parallel; the decks were built by
# `tools/sonata_style0_t3.py decks` (only the blade file differs from the stored deck); same binary and command as T44 / T84 (`openfast run.fst > run.log`).
#   sbatch --partition=sequana_cpu_dev --ntasks=7 --time=00:19:00 --job-name=s0t3_a scripts/slurm/sonata_style0_t3_of.sbatch rig_dt010/rigid rig_dt005/rigid t3/flex t3/rigid x1_flex_dt010/flex k0_rigid_dt010/rigid k1_flex_dt010/flex
#   sbatch --partition=sequana_cpu     --ntasks=2 --time=01:30:00 --job-name=s0t3_b scripts/slurm/sonata_style0_t3_of.sbatch rig_dt0025/rigid rig_dt00125/rigid
#SBATCH --export=ALL
#SBATCH --output=logs/sonata_style0/t3/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=5dce73275d748eb03d905f54d31719328b49cafba686fba03ee08738b8e238ca
echo "$README_SHA  logs/sonata_style0/t3/README.md" | sha256sum -c - || { echo "README of T3 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t3/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
ROOT=$SCRATCH/tmp/sonata_style0/t3/runs
BIN=$SCRATCH/conda-envs/openfast/bin/openfast
export OMP_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} T3 OpenFAST start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD); runs: $*"
[ "$#" -ge 1 ] || { echo "no run directory given"; exit 2; }
pids=(); names=()
for n in "$@"; do
  d=$ROOT/$n
  [ -f "$d/run.fst" ] || { echo "missing deck $d"; exit 2; }
  [ -e "$d/run.out" ] && { echo "refusing to overwrite $d/run.out"; exit 2; }
done
for n in "$@"; do
  d=$ROOT/$n
  ( cd "$d" && ulimit -t 3000 && s=$(date +%s) && nice "$BIN" run.fst > run.log 2>&1; r=$?; echo "openfast $n exit $r wall $(( $(date +%s) - s )) s $(date -Is)"; exit $r ) &
  pids+=($!); names+=("$n")
done
rc=0
for i in "${!pids[@]}"; do wait "${pids[$i]}" || rc=1; done
for n in "$@"; do echo "== $n"; tail -n 3 "$ROOT/$n/run.log"; ls -la "$ROOT/$n/run.out"; done
echo "end $(date -Is)"
exit "$rc"
