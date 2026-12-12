#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t39/%x-%j.out
# L5 T39 (odd/tasks/l5-two-way.md T39, S15 S10): the operator split and the prestress / buckling of one mesh (tools/l5tw_t39_prestress.py).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t39_fields_n20 --export=ALL,STAGE=fields,TAG=n20 scripts/slurm/l5_t39_run.sbatch
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t39_buckling_n20 --export=ALL,STAGE=buckling,TAG=n20 scripts/slurm/l5_t39_run.sbatch
# TAG n20 / n30 / n40 as in scripts/slurm/l5_t36_run.sbatch.  TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t39, never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STAGE:=buckling}" "${TAG:=n20}" "${SNAP:=$SCRATCH/tmp/l5_t22/snap}"
case "$TAG" in
  n20) RUN=$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239; LIKE=logs/l5_twoway/t24/tight60_false_means.npz ;;
  n30) RUN=$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412; LIKE=logs/l5_twoway/t28/means.npz ;;
  n40) RUN=$PWD/logs/l5_twoway/t35/run_n40; LIKE= ;;
  *) echo "TAG $TAG"; exit 2 ;;
esac
export TMPDIR=$SCRATCH/tmp/l5_t39/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STAGE=$STAGE TAG=$TAG run $RUN snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
case "$STAGE" in
  fields) ARGS=(fields --run "$RUN" --tag "$TAG" --strips-from logs/l5_twoway/t28/means.npz ${LIKE:+--like "$LIKE"}) ;;
  buckling) ARGS=(buckling --run "$RUN" --tag "$TAG") ;;
  *) echo "STAGE $STAGE"; exit 2 ;;
esac
scripts/aeroenv.sh python -u tools/l5tw_t39_prestress.py "${ARGS[@]}" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "end $(date -Is)"
