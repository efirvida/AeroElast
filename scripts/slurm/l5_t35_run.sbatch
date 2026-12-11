#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t35/%x-%j.out
# L5 T35 (odd/tasks/l5-two-way.md T35, S16): the static proxy of the settled coupled mean field (tools/l5tw_t35_static_proxy.py) and the facts of its mesh.
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t35_facts_n40 --export=ALL,STAGE=facts,TAG=n40 scripts/slurm/l5_t35_run.sbatch
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t35_solve_n20 --export=ALL,STAGE=solve,TAG=n20 scripts/slurm/l5_t35_run.sbatch
# TAG n20 / n30 = the merged-gmsh runs 11780239 / 11781412 (their case/ is read, the proxy solves their own mesh and loads); n40 = logs/l5_twoway/t35/run_n40/case (the N30 case with
# chord_divisions 40, nothing else changed).  The loads of the common set are the mean strip loads of the N30 run through the production projector of each mesh.
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t35 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STAGE:?facts|solve}" "${TAG:?n20|n30|n40}"
: "${SNAP:=$SCRATCH/tmp/l5_t22/snap}"
case "$TAG" in
  n20) RUN=$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239; LIKE=logs/l5_twoway/t24/tight60_false_means.npz ;;
  n30) RUN=$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412; LIKE=logs/l5_twoway/t28/means.npz ;;
  n40) RUN=$PWD/logs/l5_twoway/t35/run_n40; LIKE= ;;
  *) echo "TAG $TAG"; exit 2 ;;
esac
export TMPDIR=$SCRATCH/tmp/l5_t35/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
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
  facts) ARGS=(facts --run "$RUN" --out logs/l5_twoway/t35/facts_$TAG.json) ;;
  solve) ARGS=(solve --run "$RUN" --tag "$TAG" --strips-from logs/l5_twoway/t28/means.npz ${LIKE:+--like "$LIKE"}) ;;
  *) echo "STAGE $STAGE"; exit 2 ;;
esac
scripts/aeroenv.sh python -u tools/l5tw_t35_static_proxy.py "${ARGS[@]}" 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "end $(date -Is)"
