#!/bin/bash
# sonata-style0-adoption T4 item 6b / C04 (logs/sonata_style0/t4/README.md, written and hashed BEFORE any job): the OpenFAST SONATA flexible rerun with AeroDyn outputs (T3 deck, T5d OutList) on the OLD blade copy (control: the
# stored deck unchanged) and on the ADOPTED blade (only the blade file replaced). Decks built by `tools/sonata_style0_t4.py c04-decks`. One serial OpenFAST process per run directory given as argument (relative to
# $SCRATCH/tmp/sonata_style0/t4/c04), run in parallel; same binary and command as T3 / T44 / T84 (`openfast run.fst > run.log`).
#   sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=s0t4_of scripts/slurm/sonata_style0_t4_of.sbatch old/flex adopted/flex
#SBATCH --export=ALL
#SBATCH --output=logs/sonata_style0/t4/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=049473e22f6b735029bf7073f08ba4bafd852deb84003de22776dc430df538a8
echo "$README_SHA  logs/sonata_style0/t4/README.md" | sha256sum -c - || { echo "README of T4 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t4/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
ROOT=$SCRATCH/tmp/sonata_style0/t4/c04
BIN=$SCRATCH/conda-envs/openfast/bin/openfast
export OMP_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} T4 C04 OpenFAST start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD); runs: $*"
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
