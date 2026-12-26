#!/bin/bash
# L5 T131 (odd/tasks/l5-two-way.md T131, L287 / L288; pre-set logs/l5_twoway/t131/README.md): the compute-node parts of the reading of the two Zhou-configuration runs.
# Every python imports aeroelast from the FROZEN T131 snapshot (proved, exit 5 otherwise); the tools are the repository's (tools/l5tw_t131_read.py and what it wraps).
#   STEP=health : tools/l5tw_t131_read.py health of every case of CASES (the gates of README 4; may also be run on the login node)
#   STEP=rigid  : core (means.npz) + the rigid twin of each run's own case/fluid.yaml (T71's rigid step, l5tw_t5_rigid.rigid_record) + the ring read beside Z9a on that participant
#   STEP=read   : tools/l5tw_t5f_report.py (cone 0, this run's twin) + logs/l5_twoway/t71/zhou_read.py unedited (needs STEP=rigid)
#   STEP=all    : health, rigid, read in ONE job (sequana_cpu_dev takes one job of the user at a time)
# Nothing of a run is opened before its health read passes: rigid and read refuse (exit 6) a case that `tools/l5tw_t131_read.py ready` refuses.
# usage (repo root), when zhou_n20 has finished, then again with CASES=zhou_n30 (or both: the default) when zhou_n30 has:
#   sbatch --ntasks=4 --job-name=t131_read --export=ALL,STEP=all,CASES=zhou_n20 scripts/slurm/l5_t131_read.sbatch
#   scripts/aeroenv.sh python tools/l5tw_t131_read.py table                                                                  (login node; one mesh or both)
# STANDIN=true : DRY VALIDATION ONLY.  T71's run 11792251 stands in for zhou_n20 (CASES is forced to zhou_n20) and every product goes to logs/l5_twoway/t131/read_chain_check/.
#   It opens no T131 run.
# Never edit this file while one of its jobs is pending or running (bash reads it by offset, L166).
# Exit codes: 2 set-up or snapshot, 5 aeroelast not imported from the snapshot, 6 a case is not ready (health), 1 a step failed.
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:30
#SBATCH --output=logs/l5_twoway/t131/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:?health|rigid|read|all}" "${SNAP:=$SCRATCH/tmp/l5_t131/snap}" "${CASES:=zhou_n20 zhou_n30}" "${STANDIN:=false}" "${SLURM_JOB_ID:=login$$}"
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export TMPDIR=$SCRATCH/tmp/l5_t131/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
if [ "$STANDIN" = true ]; then B=logs/l5_twoway/t131/read_chain_check; FLAG=(--stand-in); CASES=zhou_n20; else B=logs/l5_twoway/t131; FLAG=(); fi
for c in $CASES; do case "$c" in zhou_n20|zhou_n30) ;; *) echo "unknown case $c"; exit 2 ;; esac; done
mkdir -p "$B"
echo "job $SLURM_JOB_ID T131 STEP=$STEP CASES=$CASES STANDIN=$STANDIN products=$B start $(date -Is) node=$(hostname) snapshot $(tr '\n' ' ' < "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t131_read.py tools/l5tw_t5_rigid.py tools/l5tw_t5f_core.py tools/l5tw_t5f_report.py logs/l5_twoway/t71/zhou_read.py logs/l5_twoway/t131/README.md "$0" | cut -c1-120
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
T="tools/l5tw_t131_read.py"

one_health() { mkdir -p "$B/$1"; $PY $T health "${FLAG[@]}" --case "$1" > "$B/$1/health.log" 2>&1; local r=$?; tail -n 12 "$B/$1/health.log"; return $r; }
one_rigid() { $PY -u $T core "${FLAG[@]}" --case "$1" > "$B/$1/core.log" 2>&1 && $PY -u $T twin "${FLAG[@]}" --case "$1" --src-root "$SNAP/src" > "$B/$1/twin.log" 2>&1; local r=$?; grep -h 'IMPORT PROOF\|^MESHER\|^PASS\|^FAIL\|^rigid N\|^ring read\|core:' "$B/$1/core.log" "$B/$1/twin.log" | cut -c1-1200; return $r; }
one_read() { $PY -u $T rows "${FLAG[@]}" --case "$1" > "$B/$1/rows.log" 2>&1; local r=$?; tail -n 3 "$B/$1/rows.log" | cut -c1-400; return $r; }
run_step() {   # one step over CASES, side by side; 0 only if every case returned 0
  local step=$1 rc=0 pids=() names=() c i r
  if [ "$step" != health ]; then
    # shellcheck disable=SC2086
    $PY $T ready "${FLAG[@]}" --case $CASES || { echo "not ready: no run is opened by STEP=$step"; return 6; }
  fi
  for c in $CASES; do "one_$step" "$c" & pids+=($!); names+=("$step $c"); done
  for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=$r; done
  return $rc
}
case "$STEP" in all) LIST="health rigid read" ;; health|rigid|read) LIST=$STEP ;; *) echo "unknown STEP"; exit 2 ;; esac
rc=0
for s in $LIST; do
  echo "== step $s $(date -Is)"; run_step "$s"; rc=$?
  [ $rc -eq 0 ] || { echo "step $s FAILED (rc $rc): the following steps are not run"; break; }
done
echo "end $(date -Is) rc $rc"; exit $rc
