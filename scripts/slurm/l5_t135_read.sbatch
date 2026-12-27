#!/bin/bash
# L5 T135 (odd/tasks/l5-two-way.md T135, L310, L311; pre-set logs/l5_twoway/t135/README.md): the compute-node parts of the reading of the two box_skin runs, the STEPs of
# scripts/slurm/l5_t129_read.sbatch with this task's runs and folders plus STEP=reread; every python imports aeroelast from the FROZEN T135 snapshot (proved, exit 5 otherwise).
#   STEP=rigid  : the rigid twin of every run of CASES from its own case/fluid.yaml (tools/l5tw_t128_read.py rigid), side by side; T129: N20 4:27, N30 7:44
#   STEP=read   : the long read of every run of CASES (core, report, rebase), rigid record = the twin of STEP=rigid; T128: 0:45 for four runs
#   STEP=nodal  : tools/l5tw_t65_nodal.py measure + flex + table of every run of CASES (needs STEP=read); T129: N20 3:30, N30 7:46
#   STEP=reread : tools/l5tw_t135_read.py reread: the flat_cut RE-READ of the run's mean field listed beside the W rows (needs STEP=rigid; one participant build per run:
#                 about the time of STEP=rigid).  Optional for the table: without it the re-read column says "no re-read product".
# CASES selects the meshes: CASES=box_n20 reads N20 alone (the N30 run is not opened), CASES="box_n20 box_n30" (default) both.
# ORDER (repo root), for one mesh C.  Nothing of a run is opened before its health read passes: every STEP refuses (exit 6) a case that `tools/l5tw_t135_read.py ready` refuses.
#   scripts/aeroenv.sh python tools/l5tw_t135_read.py health --case C                                                                            (login node)
#   E=ALL,CASES=C
#   J1=$(sbatch --parsable --ntasks=4 --job-name=t135_rigid_C  --export=$E,STEP=rigid  scripts/slurm/l5_t135_read.sbatch)
#   J2=$(sbatch --parsable --ntasks=4 --job-name=t135_read_C   --export=$E,STEP=read   --dependency=afterok:$J1 scripts/slurm/l5_t135_read.sbatch)
#   J3=$(sbatch --parsable --ntasks=4 --job-name=t135_nodal_C  --export=$E,STEP=nodal  --dependency=afterok:$J2 scripts/slurm/l5_t135_read.sbatch)
#   J4=$(sbatch --parsable --ntasks=4 --job-name=t135_reread_C --export=$E,STEP=reread --dependency=afterok:$J1 scripts/slurm/l5_t135_read.sbatch)
#   scripts/aeroenv.sh python tools/l5tw_t135_read.py table --case C          (login node; `table` without --case when both meshes are read)
# STANDIN=true : DRY VALIDATION ONLY.  The flat_cut partner runs of T126 stand in for the box runs and every product goes to logs/l5_twoway/t135/read_chain_check/
#   (the tool's --stand-in).  It opens no T135 run.
# DIAG=true : the DIAGNOSTIC READ of box_n30 OUTSIDE THE PRE-SET (user decision 2026-12-27; logs/l5_twoway/t135/diagnostic_n30/README.md, hashed).  CASES=box_n30 only;
#   the tool's --diagnostic accepts the run with exactly the failed health check recorded there and refuses anything else (exit 6); every product goes to
#   logs/l5_twoway/t135/diagnostic_n30/ and every .md the steps write there gets the diagnostic label as its first line.  Submit with
#   --output=logs/l5_twoway/t135/diagnostic_n30/job-%x-%j.out and E=ALL,CASES=box_n30,DIAG=true; the table: tools/l5tw_t135_read.py table --diagnostic --case box_n30.
#   Without DIAG=true this script refuses box_n30 exactly as before.
# Every step fits sequana_cpu_dev (20 min).  Never edit this file while one of its jobs is pending or running (bash reads it by offset, L166).
# Exit codes: 2 set-up or snapshot, 5 aeroelast not imported from the snapshot, 6 a case is not ready (health), 1 a step failed.
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:30
#SBATCH --output=logs/l5_twoway/t135/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:?rigid|read|nodal|reread}" "${SNAP:=$SCRATCH/tmp/l5_t135/snap}" "${CASES:=box_n20 box_n30}" "${STANDIN:=false}" "${DIAG:=false}" "${SLURM_JOB_ID:=login$$}"
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export TMPDIR=$SCRATCH/tmp/l5_t135/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
declare -A RUN
LABEL=""; TITLE="# L5 T135"
if [ "$DIAG" = true ]; then
  [ "$STANDIN" != true ] && [ "$CASES" = box_n30 ] || { echo "DIAG=true reads CASES=box_n30 alone and does not combine with STANDIN"; exit 2; }
  B=logs/l5_twoway/t135/diagnostic_n30; FLAG=(--diagnostic)
  RUN=([box_n30]=$SCRATCH/l5_twoway/t135/box_n30-11801339)
  LABEL="DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)"; TITLE="# $LABEL: L5 T135"
elif [ "$STANDIN" = true ]; then
  B=logs/l5_twoway/t135/read_chain_check; FLAG=(--stand-in)
  RUN=([box_n20]=$SCRATCH/l5_twoway/t126/cut_n20-11800099 [box_n30]=$SCRATCH/l5_twoway/t126/cut_n30-11800097)
else
  B=logs/l5_twoway/t135; FLAG=()
  RUN=([box_n20]=$SCRATCH/l5_twoway/t135/box_n20-11801338 [box_n30]=$SCRATCH/l5_twoway/t135/box_n30-11801339)
fi
for c in $CASES; do [ -n "${RUN[$c]:-}" ] || { echo "unknown case $c"; exit 2; }; done
echo "job $SLURM_JOB_ID T135 STEP=$STEP CASES=$CASES STANDIN=$STANDIN DIAG=$DIAG products=$B start $(date -Is) snapshot $(tr '\n' ' ' < "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t135_read.py tools/l5tw_t129_read.py tools/l5tw_t128_read.py tools/l5tw_t126_read.py tools/l5tw_t65_nodal.py tools/l5tw_t5f_core.py tools/l5tw_t5f_report.py tools/l5tw_t47_rebase.py "$0" | cut -c1-120
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
# shellcheck disable=SC2086
$PY tools/l5tw_t135_read.py ready "${FLAG[@]}" --case $CASES || { echo "not ready: no run is opened"; exit 6; }

# DIAG: the label as the first line of every .md a step wrote under the folders given (the tools that write them know nothing of the diagnostic)
label_md() { [ -z "$LABEL" ] || find "$@" -name '*.md' -exec sed -i "1i **$LABEL**\n" {} +; }
one_rigid() { $PY -u tools/l5tw_t128_read.py rigid --yaml "${RUN[$1]}/case/fluid.yaml" --src-root "$SNAP/src" --out "$B/rigid_n${1##*_n}.json" > "$B/rigid_n${1##*_n}.log" 2>&1; }
one_read() {
  local c=$1 o=$B/$1/long n=${1##*_n}; mkdir -p "$o"
  { $PY -u tools/l5tw_t5f_core.py "${RUN[$c]}" "$o/means.npz" \
    && $PY -u tools/l5tw_t5f_report.py --out "$o/report" --run n20="${RUN[$c]}" --means n20="$o/means.npz" --rigid "$B/rigid_n$n.json" \
    && $PY tools/l5tw_t47_rebase.py --report "$o/report.json" --out "$o/rebase" --ours "T135 $c" --title "$TITLE $c (R rows here are the constants of t44/dt_refs5.json, not this run's twin)"; } > "$o/read.log" 2>&1
  local r=$?; label_md "$o"; return $r
}
one_nodal() {
  local c=$1 o=$B/$1/nodal n=${1##*_n}; mkdir -p "$o"
  local s=(--run "${RUN[$c]}" --stored-rigid "$B/rigid_n$n.json")
  { $PY -u tools/l5tw_t65_nodal.py measure "${s[@]}" --out "$o/measure.json" && $PY -u tools/l5tw_t65_nodal.py flex "${s[@]}" --out "$o/flex.json" \
    && $PY -u tools/l5tw_t65_nodal.py table "${s[@]}" --measure "$o/measure.json" --flex "$o/flex.json" --report "$B/$c/long/report.json" --out "$o"; } > "$o/nodal.log" 2>&1
  local r=$?; label_md "$o"; return $r
}
one_reread() { mkdir -p "$B/$1"; $PY -u tools/l5tw_t135_read.py reread "${FLAG[@]}" --case "$1" --src-root "$SNAP/src" > "$B/$1/reread.log" 2>&1; }
rc=0; pids=(); names=()
for c in $CASES; do
  case "$STEP" in
    rigid)  one_rigid "$c" & ;;
    read)   one_read "$c" & ;;
    nodal)  one_nodal "$c" & ;;
    reread) one_reread "$c" & ;;
    *) echo "unknown STEP"; exit 2 ;;
  esac
  pids+=($!); names+=("$STEP $c")
done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
