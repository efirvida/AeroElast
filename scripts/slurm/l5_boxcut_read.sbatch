#!/bin/bash
# Compute steps of the reading of the box_cut coupled runs (rule: logs/l5_twoway/boxcut/README.md): the steps of l5_t135_read.sbatch in one job,
# every python importing aeroelast from the frozen snapshot of the runs. CASES: cases already accepted by `tools/l5tw_boxcut_read.py health`.
# Exit codes: 2 set-up, 5 wrong import, 6 a case is not ready, 1 a step failed. Never edit while pending or running.
#SBATCH --job-name=boxcut_read
#SBATCH --partition=sequana_cpu_dev
#SBATCH --ntasks=8
#SBATCH --time=00:19:30
#SBATCH --output=logs/l5_twoway/boxcut/read/job-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${CASES:?}" "${SNAP:=$SCRATCH/tmp/l5_boxcut/snap}"
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export TMPDIR=$SCRATCH/tmp/l5_boxcut/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" || exit 5
for c in $CASES; do $PY tools/l5tw_boxcut_read.py ready --case "$c" || exit 6; done

one() {
  local c=$1 n=${1##*_n} b=logs/l5_twoway/boxcut/read/$1 run
  run=$(sed -n 's/^ "run": "\(.*\)",$/\1/p' "$b/$c/gates.json")
  local o=$b/$c/long d=$b/$c/nodal
  mkdir -p "$o" "$d"
  $PY -u tools/l5tw_t128_read.py rigid --yaml "$run/case/fluid.yaml" --src-root "$SNAP/src" --out "$b/rigid_n$n.json" > "$b/rigid_n$n.log" 2>&1 || return 1
  echo "$c rigid done $(date +%T)"
  {
    $PY -u tools/l5tw_t5f_core.py "$run" "$o/means.npz" &&
    $PY -u tools/l5tw_t5f_report.py --out "$o/report" --run n20="$run" --means n20="$o/means.npz" --rigid "$b/rigid_n$n.json" &&
    $PY tools/l5tw_t47_rebase.py --report "$o/report.json" --out "$o/rebase" --ours "$c" --title "# $c"
  } > "$o/read.log" 2>&1 || return 1
  echo "$c read done $(date +%T)"
  {
    $PY -u tools/l5tw_t65_nodal.py measure --run "$run" --stored-rigid "$b/rigid_n$n.json" --out "$d/measure.json" &&
    $PY -u tools/l5tw_t65_nodal.py flex --run "$run" --stored-rigid "$b/rigid_n$n.json" --out "$d/flex.json" &&
    $PY -u tools/l5tw_t65_nodal.py table --run "$run" --stored-rigid "$b/rigid_n$n.json" --measure "$d/measure.json" --flex "$d/flex.json" --report "$o/report.json" --out "$d"
  } > "$d/nodal.log" 2>&1 || return 1
  echo "$c nodal done $(date +%T)"
}

rc=0; pids=()
for c in $CASES; do one "$c" & pids+=($!); done
for p in "${pids[@]}"; do wait "$p" || rc=1; done
echo "rc $rc"; exit $rc
