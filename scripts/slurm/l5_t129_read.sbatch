#!/bin/bash
# L5 T129 (odd/tasks/l5-two-way.md T129, L285; pre-set logs/l5_twoway/t129/README.md): the compute-node parts of the reading of the two follower runs, the STEPs of
# scripts/slurm/l5_t128_rigid.sbatch with this task's runs and folders; every python imports aeroelast from the FROZEN T129 snapshot (proved, exit 5 otherwise).
#   STEP=rigid : the rigid twins N20 and N30 from each run's own case/fluid.yaml (tools/l5tw_t128_read.py rigid), side by side; T128 job 11800472 took 8:31 (N20 4:33, N30 8:31)
#   STEP=read  : the long read of every run of CASES (core, report, rebase), rigid record = the twin of STEP=rigid; T128: 0:45 for four runs
#   STEP=nodal : tools/l5tw_t65_nodal.py measure + flex + table of every run of CASES, side by side (needs STEP=read); T128: 7:32 for four runs (N20 alone 3:17)
# ORDER (repo root).  Nothing of a run is opened before its health read passes: every STEP refuses (exit 6) a case that `tools/l5tw_t129_read.py ready` refuses.
#   scripts/aeroenv.sh python tools/l5tw_t129_read.py health --case fol_n20 ; scripts/aeroenv.sh python tools/l5tw_t129_read.py health --case fol_n30      (login node)
#   J1=$(sbatch --parsable --ntasks=4 --job-name=t129_rigid --export=ALL,STEP=rigid scripts/slurm/l5_t129_read.sbatch)
#   J2=$(sbatch --parsable --ntasks=4 --job-name=t129_read  --export=ALL,STEP=read  --dependency=afterok:$J1 scripts/slurm/l5_t129_read.sbatch)
#   J3=$(sbatch --parsable --ntasks=4 --job-name=t129_nodal --export=ALL,STEP=nodal --dependency=afterok:$J2 scripts/slurm/l5_t129_read.sbatch)
#   scripts/aeroenv.sh python tools/l5tw_t129_read.py table                                                                                                   (login node)
# STANDIN=true : DRY VALIDATION ONLY.  The dead-load partner runs of T126 stand in for the follower runs and every product goes to logs/l5_twoway/t129/read_chain_check/
#   (the tool's --stand-in).  It opens no T129 run.
# Every step fits sequana_cpu_dev (20 min).  Never edit this file while one of its jobs is pending or running (bash reads it by offset, L166).
# Exit codes: 2 set-up or snapshot, 5 aeroelast not imported from the snapshot, 6 a case is not ready (health), 1 a step failed.
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:30
#SBATCH --output=logs/l5_twoway/t129/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:?rigid|read|nodal}" "${SNAP:=$SCRATCH/tmp/l5_t129/snap}" "${CASES:=fol_n20 fol_n30}" "${STANDIN:=false}" "${SLURM_JOB_ID:=login$$}"
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export TMPDIR=$SCRATCH/tmp/l5_t129/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
declare -A RUN
if [ "$STANDIN" = true ]; then
  B=logs/l5_twoway/t129/read_chain_check; FLAG=(--stand-in)
  RUN=([fol_n20]=$SCRATCH/l5_twoway/t126/cut_n20-11800099 [fol_n30]=$SCRATCH/l5_twoway/t126/cut_n30-11800097)
else
  B=logs/l5_twoway/t129; FLAG=()
  RUN=([fol_n20]=$SCRATCH/l5_twoway/t129/fol_n20-11800866 [fol_n30]=$SCRATCH/l5_twoway/t129/fol_n30-11800867)
fi
for c in $CASES; do [ -n "${RUN[$c]:-}" ] || { echo "unknown case $c"; exit 2; }; done
echo "job $SLURM_JOB_ID T129 STEP=$STEP CASES=$CASES STANDIN=$STANDIN products=$B start $(date -Is) snapshot $(tr '\n' ' ' < "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t129_read.py tools/l5tw_t128_read.py tools/l5tw_t65_nodal.py tools/l5tw_t5f_core.py tools/l5tw_t5f_report.py tools/l5tw_t47_rebase.py "$0" | cut -c1-120
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
# shellcheck disable=SC2086
$PY tools/l5tw_t129_read.py ready "${FLAG[@]}" --case $CASES || { echo "not ready: no run is opened"; exit 6; }

one_rigid() { $PY -u tools/l5tw_t128_read.py rigid --yaml "${RUN[$1]}/case/fluid.yaml" --src-root "$SNAP/src" --out "$B/rigid_n${1##*_n}.json" > "$B/rigid_n${1##*_n}.log" 2>&1; }
one_read() {
  local c=$1 o=$B/$1/long n=${1##*_n}; mkdir -p "$o"
  { $PY -u tools/l5tw_t5f_core.py "${RUN[$c]}" "$o/means.npz" \
    && $PY -u tools/l5tw_t5f_report.py --out "$o/report" --run n20="${RUN[$c]}" --means n20="$o/means.npz" --rigid "$B/rigid_n$n.json" \
    && $PY tools/l5tw_t47_rebase.py --report "$o/report.json" --out "$o/rebase" --ours "T129 $c" --title "# L5 T129 $c (R rows here are the constants of t44/dt_refs5.json, not this run's twin)"; } > "$o/read.log" 2>&1
}
one_nodal() {
  local c=$1 o=$B/$1/nodal n=${1##*_n}; mkdir -p "$o"
  local s=(--run "${RUN[$c]}" --stored-rigid "$B/rigid_n$n.json")
  { $PY -u tools/l5tw_t65_nodal.py measure "${s[@]}" --out "$o/measure.json" && $PY -u tools/l5tw_t65_nodal.py flex "${s[@]}" --out "$o/flex.json" \
    && $PY -u tools/l5tw_t65_nodal.py table "${s[@]}" --measure "$o/measure.json" --flex "$o/flex.json" --report "$B/$c/long/report.json" --out "$o"; } > "$o/nodal.log" 2>&1
}
rc=0; pids=(); names=()
for c in $CASES; do
  case "$STEP" in
    rigid) one_rigid "$c" & ;;
    read)  one_read "$c" & ;;
    nodal) one_nodal "$c" & ;;
    *) echo "unknown STEP"; exit 2 ;;
  esac
  pids+=($!); names+=("$STEP $c")
done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
