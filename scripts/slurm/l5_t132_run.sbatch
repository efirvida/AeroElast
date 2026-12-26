#!/bin/bash
# L5 T132 (odd/tasks/l5-two-way.md T132; pre-set logs/l5_twoway/t132/README.md): compute-node steps. No coupled run.
#   STEPS=of    : OpenFAST fixed-geometry twins, one task per (tag, case) of CASES (decks by `tools/l5tw_t132_d3.py decks` on the login node first)
#   STEPS=shell : M4, per mesh the snapshot participant (flat_cut) and the chord-line read of the mean field
#   STEPS=bd    : M3, per mesh BeamDyn standalone linear with K(6,6) scaled (variants ctl A Ab B)
# sbatch --ntasks=10 --job-name=t132_of  --export=ALL,STEPS=of,CASES="p0 pL pR pNR pLR" scripts/slurm/l5_t132_run.sbatch
# sbatch --ntasks=6  --job-name=t132_sb  --export=ALL,STEPS="shell bd" scripts/slurm/l5_t132_run.sbatch
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t132/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEPS:?of|shell|bd}" "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${TAGS:=n20 n30}" "${CASES:=}" "${SLURM_JOB_ID:=login$$}"
B=logs/l5_twoway/t132
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t132/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t132"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T132 STEPS=$STEPS TAGS=$TAGS CASES=$CASES start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd logs/l5_twoway/t93 && sha256sum --quiet -c rule.sha256 ) || { echo "RULE.md of T93 does not match rule.sha256: refusing to run"; exit 4; }
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
( cd $B && tail -n +2 preset_sha256.txt | sha256sum --quiet -c ) || { echo "the pre-set differs from preset_sha256.txt: refusing to run"; exit 4; }
echo "pre-set: $(head -1 $B/preset_sha256.txt)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t132_d3.py $B/README.md "$0" | cut -c1-110
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
rc=0; pids=(); names=()
for s in $STEPS; do case "$s" in
  of)
    for t in $TAGS; do for c in $CASES; do
      ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; t0=$(date +%s); $PY -u tools/l5tw_t132_d3.py of --tag "$t" "$c" 2>&1 | grep -v -i "$FILT"; r=${PIPESTATUS[0]}; echo "$t $c wall $(( $(date +%s) - t0 )) s"; exit "$r" ) & pids+=($!); names+=("of $t $c"); done; done ;;
  shell)
    for t in $TAGS; do mkdir -p $B/$t
      ( export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2; $PY -u tools/l5tw_t132_d3.py shell --tag "$t" --snap-src "$SNAP/src" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/shell.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("shell $t"); done ;;
  bd)
    for t in $TAGS; do mkdir -p $B/$t
      ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; $PY -u tools/l5tw_t132_d3.py bd --tag "$t" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/bd.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("bd $t"); done ;;
  *) echo "unknown step $s"; exit 2 ;;
esac; done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
