#!/bin/bash
# L5 T133 (odd/tasks/l5-two-way.md T133; pre-set logs/l5_twoway/t133/README.md): compute-node steps. No coupled run.
#   STEPS=shell : per mesh of TAGS the snapshot participant, the load split (loads.npz), the solid mesh of the run's case, K_eff, one solve per component
#   STEPS=bd    : per mesh of TAGS BeamDyn standalone linear per component, total, unit-torque bands (needs loads.npz of that mesh)
# sbatch --ntasks=8 --job-name=t133_s20 --export=ALL,STEPS=shell,TAGS=n20 scripts/slurm/l5_t133_run.sbatch
# sbatch --ntasks=2 --job-name=t133_bd  --export=ALL,STEPS=bd scripts/slurm/l5_t133_run.sbatch
# sbatch --ntasks=6 --job-name=t133_b --export=ALL,STEPS="shell bd",TAGS_SHELL=n30,EXTRA=--reuse-loads scripts/slurm/l5_t133_run.sbatch   (EXTRA goes to the shell step)
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t133/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEPS:?shell|bd}" "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${TAGS:=n20 n30}" "${TAGS_SHELL:=$TAGS}" "${TAGS_BD:=$TAGS}" "${EXTRA:=}" "${SLURM_JOB_ID:=login$$}" "${THREADS:=4}"
B=logs/l5_twoway/t133
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t133/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t133"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T133 STEPS=$STEPS TAGS_SHELL=$TAGS_SHELL TAGS_BD=$TAGS_BD EXTRA=$EXTRA start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
( cd $B && tail -n +2 preset_sha256.txt | sha256sum --quiet -c ) || { echo "the pre-set differs from preset_sha256.txt: refusing to run"; exit 4; }
echo "pre-set: $(head -1 $B/preset_sha256.txt) $(tail -1 $B/preset_sha256.txt | cut -c1-16)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t133_split.py $B/README.md "$0" | cut -c1-110
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
rc=0; pids=(); names=()
for s in $STEPS; do case "$s" in
  shell)
    for t in $TAGS_SHELL; do mkdir -p $B/$t
      ( export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS; $PY -u tools/l5tw_t133_split.py shell --tag "$t" --snap-src "$SNAP/src" $EXTRA 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/shell-$SLURM_JOB_ID.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("shell $t"); done ;;
  bd)
    for t in $TAGS_BD; do mkdir -p $B/$t
      ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; $PY -u tools/l5tw_t133_split.py bd --tag "$t" 2>&1 | grep --line-buffered -v -i "$FILT" > $B/$t/bd-$SLURM_JOB_ID.log; exit "${PIPESTATUS[0]}" ) & pids+=($!); names+=("bd $t"); done ;;
  *) echo "unknown step $s"; exit 2 ;;
esac; done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
echo "end $(date -Is) rc $rc"; exit $rc
