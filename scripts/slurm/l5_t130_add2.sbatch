#!/bin/bash
# L5 T130 addendum 2 (logs/l5_twoway/t130/addendum2/README.md): the two measurements addendum 1 named under RULE 5 clause 4b, N20 and N30, frozen T126 snapshot.
#   replay : tools/l5tw_t130_addendum.py replay4  (T107's four-state static replay on the T126 mean field: dead, direction, moment axis, both)
#   of     : tools/l5tw_t130_addendum.py vc-of    (OpenFAST fixed-geometry twins V-c and `none`; decks by `vc-decks` on the login node first)
# sbatch --ntasks=6 --job-name=t130a2 scripts/slurm/l5_t130_add2.sbatch        STEPS defaults to "replay of", TAGS to "n20 n30"
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:20:00
#SBATCH --output=logs/l5_twoway/t130/addendum2/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${TAGS:=n20 n30}" "${STEPS:=replay of}" "${SLURM_JOB_ID:=login$$}"
B=logs/l5_twoway/t130/addendum2
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t130/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t130_add2"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T130 addendum2 STEPS=$STEPS TAGS=$TAGS start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd logs/l5_twoway/t93 && sha256sum --quiet -c rule.sha256 ) || { echo "RULE.md of T93 does not match rule.sha256: refusing to run"; exit 4; }
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t130_addendum.py tools/l5tw_t130_terms.py tools/l5tw_t107_replay.py tools/l5tw_t80_reverse_swap.py tools/l5tw_t93_swap.py $B/README.md logs/l5_twoway/t130/addendum1/ADDENDUM.md "$0" | cut -c1-130
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
rc=0; pids=(); names=()
for s in $STEPS; do case "$s" in
  replay)
    for t in $TAGS; do mkdir -p $B/$t
      ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; $PY -u tools/l5tw_t130_addendum.py replay4 --tag "$t" --snap-src "$SNAP/src" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/replay4.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("replay4 $t"); done ;;
  of)
    for t in $TAGS; do mkdir -p $B/$t; for c in Vc none; do
      ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; t0=$(date +%s); $PY -u tools/l5tw_t130_addendum.py vc-of --tag "$t" "$c" 2>&1 | grep -v -i "$FILT"; r=${PIPESTATUS[0]}; echo "$t $c wall $(( $(date +%s) - t0 )) s"; exit "$r" ) & pids+=($!); names+=("of $t $c"); done; done ;;
  *) echo "unknown step $s"; exit 2 ;;
esac; done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
