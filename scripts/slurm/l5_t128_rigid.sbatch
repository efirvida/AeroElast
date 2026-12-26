#!/bin/bash
# L5 T128 (odd/tasks/l5-two-way.md T128, L281): the compute-node parts of the closing table on the corrected mesher; every python imports aeroelast from the FROZEN T126 snapshot (proved, exit 5 otherwise).
#   STEP=rigid : the rigid twins N20 and N30 (tools/l5tw_t128_read.py rigid, the cut runs' own case/fluid.yaml), side by side; pre-fix twins took 5:02 (N20) and 9:04 (N30)
#   STEP=read  : the long read of every run of CASES (core, report, rebase: the steps of scripts/slurm/l5_t69_read.sbatch that carry a row), rigid record = the twin of STEP=rigid
#   STEP=nodal : tools/l5tw_t65_nodal.py measure + flex + table of every run of CASES, side by side (needs STEP=read); T69 N30 took 10:38
# sbatch --ntasks=4 --job-name=t128_rigid --export=ALL,STEP=rigid scripts/slurm/l5_t128_rigid.sbatch       CASES (space separated) defaults to the four runs
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:30
#SBATCH --output=logs/l5_twoway/t128/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:?rigid|read|nodal}" "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${CASES:=cut_n20 cut_n30 ring_n20 ring_n30}" "${SLURM_JOB_ID:=login$$}"
B=logs/l5_twoway/t128
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export TMPDIR=$SCRATCH/tmp/l5_t128/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
declare -A RUN=([cut_n20]=$SCRATCH/l5_twoway/t126/cut_n20-11800099 [cut_n30]=$SCRATCH/l5_twoway/t126/cut_n30-11800097 [ring_n20]=$SCRATCH/l5_twoway/t126/ring_n20-11800098 [ring_n30]=$SCRATCH/l5_twoway/t126/ring_n30-11800096)
echo "job $SLURM_JOB_ID T128 STEP=$STEP CASES=$CASES start $(date -Is) snapshot $(cat "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t128_read.py tools/l5tw_t65_nodal.py tools/l5tw_t5f_report.py tools/l5tw_t47_rebase.py "$0" | cut -c1-120
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }

one_rigid() { $PY -u tools/l5tw_t128_read.py rigid --yaml "${RUN[cut_n$1]}/case/fluid.yaml" --src-root "$SNAP/src" --out $B/rigid_n$1.json > $B/rigid_n$1.log 2>&1; }
one_read() {
  local c=$1 o=$B/$1/long n=${1##*_n}; mkdir -p "$o"
  { $PY -u tools/l5tw_t5f_core.py "${RUN[$c]}" "$o/means.npz" \
    && $PY -u tools/l5tw_t5f_report.py --out "$o/report" --run n20="${RUN[$c]}" --means n20="$o/means.npz" --rigid $B/rigid_n$n.json \
    && $PY tools/l5tw_t47_rebase.py --report "$o/report.json" --out "$o/rebase" --ours "T128 $c" --title "# L5 T128 $c (R rows here are the constants of t44/dt_refs5.json, not this run's twin)"; } > "$o/read.log" 2>&1
}
one_nodal() {
  local c=$1 o=$B/$1/nodal n=${1##*_n}; mkdir -p "$o"
  local s=(--run "${RUN[$c]}" --stored-rigid $B/rigid_n$n.json)
  { $PY -u tools/l5tw_t65_nodal.py measure "${s[@]}" --out "$o/measure.json" && $PY -u tools/l5tw_t65_nodal.py flex "${s[@]}" --out "$o/flex.json" \
    && $PY -u tools/l5tw_t65_nodal.py table "${s[@]}" --measure "$o/measure.json" --flex "$o/flex.json" --report $B/$c/long/report.json --out "$o"; } > "$o/nodal.log" 2>&1
}
rc=0; pids=(); names=()
case "$STEP" in
  rigid) for n in 20 30; do one_rigid $n & pids+=($!); names+=("rigid_n$n"); done ;;
  read)  for c in $CASES; do one_read "$c" & pids+=($!); names+=("read $c"); done ;;
  nodal) for c in $CASES; do one_nodal "$c" & pids+=($!); names+=("nodal $c"); done ;;
  *) echo "unknown STEP"; exit 2 ;;
esac
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
