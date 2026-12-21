#!/bin/bash
# sonata-style0-adoption T4 / C05 (logs/sonata_style0/t4/README_c10_c11_c05.md section 3, written and hashed BEFORE this job): the T52 DT 0.00125 flexible OpenFAST deck with the AeroDyn node outputs, on the OLD blade copy
# (control: the T52 deck unchanged) and on the ADOPTED blade (only the blade file replaced). Decks built by `tools/sonata_style0_t4.py c04-decks --src $SCRATCH/l5_twoway/t52/of_dt00125/flex --root $SCRATCH/tmp/sonata_style0/t4/c05`.
# One serial OpenFAST process per run directory given as argument (relative to $SCRATCH/tmp/sonata_style0/t4/c05), side by side; same binary and command as T52 / T3 / T84 (`openfast run.fst > run.log`). ~22 min recorded: not the dev partition.
#   sbatch --partition=sequana_cpu --ntasks=2 --time=00:45:00 --job-name=s0t4_c05 scripts/slurm/sonata_style0_t4_c05.sbatch old/flex adopted/flex
#SBATCH --export=ALL
#SBATCH --output=logs/sonata_style0/t4/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
ADD_SHA=21f0202c3086e137267b8f64a1dba875058004cc85f5bbdac5201b543429102a
echo "$ADD_SHA  logs/sonata_style0/t4/README_c10_c11_c05.md" | sha256sum -c - || { echo "addendum of T4 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t4/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
ROOT=$SCRATCH/tmp/sonata_style0/t4/c05
BIN=$SCRATCH/conda-envs/openfast/bin/openfast
export OMP_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} T4 C05 OpenFAST start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD); runs: $*"
[ "$#" -ge 1 ] || { echo "no run directory given"; exit 2; }
pids=(); names=()
for n in "$@"; do
  d=$ROOT/$n
  [ -f "$d/run.fst" ] || { echo "missing deck $d"; exit 2; }
  [ -e "$d/run.out" ] && { echo "refusing to overwrite $d/run.out"; exit 2; }
done
for n in "$@"; do
  d=$ROOT/$n
  ( cd "$d" && ulimit -t 4200 && s=$(date +%s) && nice "$BIN" run.fst > run.log 2>&1; r=$?; echo "openfast $n exit $r wall $(( $(date +%s) - s )) s $(date -Is)"; exit $r ) &
  pids+=($!); names+=("$n")
done
rc=0
for i in "${!pids[@]}"; do wait "${pids[$i]}" || rc=1; done
for n in "$@"; do echo "== $n"; tail -n 3 "$ROOT/$n/run.log"; ls -la "$ROOT/$n/run.out"; done
echo "end $(date -Is)"
exit "$rc"
