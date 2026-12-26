#!/bin/bash
# L5 T130 (odd/tasks/l5-two-way.md T130, L285; README logs/l5_twoway/t130/README.md): the compute-node steps of the T93 term study repeated on the T126 fields. No coupled run, no shell solve.
#   STEP=shell : per mesh, the participant of the run's own case from the FROZEN T126 snapshot (proved, exit 5 otherwise) with flat_cut / box_skin / ring: fed field, profiles, static replay dead / follower
#   STEP=bd    : per mesh, BeamDyn standalone linear / nonlinear on the 0R blade under that field's mean nodal loads (T84 / T68 / T53 recipe)
#   STEP=of    : the nine OpenFAST fixed-geometry twins of every mesh of TAGS, one task each (decks by `tools/l5tw_t130_terms.py decks` on the login node first)
# sbatch --ntasks=4  --job-name=t130_shell --export=ALL,STEP=shell scripts/slurm/l5_t130_read.sbatch      TAGS (space separated) defaults to "n20 n30"
# sbatch --ntasks=8  --job-name=t130_bd    --export=ALL,STEP=bd    scripts/slurm/l5_t130_read.sbatch
# sbatch --ntasks=18 --job-name=t130_of    --export=ALL,STEP=of    scripts/slurm/l5_t130_read.sbatch
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:30
#SBATCH --output=logs/l5_twoway/t130/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:?shell|bd|of}" "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${TAGS:=n20 n30}" "${SLURM_JOB_ID:=login$$}"
B=logs/l5_twoway/t130
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t130/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t130"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T130 STEP=$STEP TAGS=$TAGS start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd logs/l5_twoway/t93 && sha256sum --quiet -c rule.sha256 ) || { echo "RULE.md of T93 does not match rule.sha256: refusing to run"; exit 4; }
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t130_terms.py tools/l5tw_t80_reverse_swap.py tools/l5tw_t93_swap.py tools/l5tw_t84_bd.py tools/l5tw_t68_bd.py tools/l5tw_t53_bd.py "$0" | cut -c1-120
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
rc=0; pids=(); names=()
case "$STEP" in
  shell)
    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
    for t in $TAGS; do mkdir -p $B/$t
      ( $PY -u tools/l5tw_t130_terms.py shell --tag "$t" --snap-src "$SNAP/src" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/shell.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("shell $t"); done ;;
  bd)
    export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
    for t in $TAGS; do mkdir -p $B/$t
      ( $PY -u tools/l5tw_t130_terms.py bd --tag "$t" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/bd.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("bd $t"); done ;;
  of)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    for t in $TAGS; do for c in none flap edge twist axial all Va Vb Vab; do
      ( t0=$(date +%s); $PY -u tools/l5tw_t130_terms.py of --tag "$t" "$c" 2>&1 | grep -v -i "$FILT"; r=${PIPESTATUS[0]}; echo "$t $c wall $(( $(date +%s) - t0 )) s"; exit "$r" ) & pids+=($!); names+=("of $t $c"); done; done ;;
  *) echo "unknown STEP"; exit 2 ;;
esac
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
