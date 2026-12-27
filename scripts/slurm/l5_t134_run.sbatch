#!/bin/bash
# L5 T134 (odd/tasks/l5-two-way.md T134; pre-set logs/l5_twoway/t134/README.md): compute-node steps of U1. No coupled run.
#   STEPS=solve : per mesh of TAGS the solid mesh of the run's case, K_eff, one factorisation, the unit cases R / S of every station, parked K control
#   STEPS=bd    : the same unit cases on BeamDyn linear (0R blade)
# The job runs the copy of the tool named by TOOL (taken at submission), never the working file:
#   D=$SCRATCH/tmp/l5_t134/tool-$(date +%H%M%S); mkdir -p $D; cp tools/l5tw_t134_section.py $D/
#   sbatch --ntasks=8 --job-name=t134_u1 --export=ALL,STEPS="solve bd",TOOL=$D/l5tw_t134_section.py scripts/slurm/l5_t134_run.sbatch
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t134/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEPS:?solve|bd}" "${TOOL:?copy of tools/l5tw_t134_section.py}" "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${TAGS:=n20 n30}" "${SLURM_JOB_ID:=login$$}" "${THREADS:=3}"
B=logs/l5_twoway/t134
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 T134_REPO=$PWD
export TMPDIR=$SCRATCH/tmp/l5_t134/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t134"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T134 STEPS=$STEPS TAGS=$TAGS start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
for f in preset addendum1 addendum2; do
  ( cd $B && tail -n +2 ${f}_sha256.txt | sha256sum --quiet -c ) || { echo "$f differs from its hash file: refusing to run"; exit 4; }
  echo "$f: $(head -1 $B/${f}_sha256.txt) $(tail -1 $B/${f}_sha256.txt | cut -c1-16)"
done
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum "$TOOL" $B/README.md "$0" | cut -c1-110
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
rc=0; pids=(); names=()
for s in $STEPS; do case "$s" in
  solve)
    for t in $TAGS; do mkdir -p $B/$t
      ( export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS; $PY -u "$TOOL" solve --tag "$t" --snap-src "$SNAP/src" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/solve-$SLURM_JOB_ID.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("solve $t"); done ;;
  bd)
    ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; $PY -u "$TOOL" bd 2>&1 | grep --line-buffered -v -i "$FILT" > $B/bd-$SLURM_JOB_ID.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("bd") ;;
  *) echo "unknown step $s"; exit 2 ;;
esac; done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
