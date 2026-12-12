#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=16
#SBATCH --time=01:55:00
#SBATCH --output=logs/l5_twoway/t40/%x-%j.out
# L5 T40 (odd/tasks/l5-two-way.md T40, S15 S10): the independent arbiter of T39 (tools/l5tw_t40_arbiter.py).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu --ntasks=16 --job-name=t40_ccx_n20 --export=ALL,STAGE=ccx,TAG=n20 scripts/slurm/l5_t40_run.sbatch
#   sbatch --partition=sequana_cpu --ntasks=8 --job-name=t40_web_n40_f2 --export=ALL,STAGE=webend,TAG=n40,FLOOR=0.002 scripts/slurm/l5_t40_run.sbatch
# TAG n20 / n30 / n40 as in scripts/slurm/l5_t36_run.sbatch.  CalculiX: ccx_i8_pardiso of the venv (T10).  TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t40, never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STAGE:=ccx}" "${TAG:=n20}" "${SNAP:=$SCRATCH/tmp/l5_t22/snap}"
case "$TAG" in
  n20) RUN=$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239 ;;
  n30) RUN=$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412 ;;
  n40) RUN=$PWD/logs/l5_twoway/t35/run_n40 ;;
  *) echo "TAG $TAG"; exit 2 ;;
esac
export TMPDIR=$SCRATCH/tmp/l5_t40/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STAGE=$STAGE TAG=$TAG run $RUN snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
case "$STAGE" in
  ccx) ARGS=(ccx --run "$RUN" --tag "$TAG" --workdir "$SCRATCH/tmp/l5_t40/ccx_$TAG${NEV:+_nev$NEV}" --threads "${SLURM_NTASKS:-8}" ${REUSE:+--reuse} ${NEV:+--nev "$NEV"}) ;;
  closure) ARGS=(closure --run "$RUN" --tag "$TAG") ;;
  webwave) ARGS=(webwave --tag "$TAG" ${FLOOR:+--floor "$FLOOR"}) ;;
  webend) ARGS=(webend --run "$RUN" --tag "$TAG" ${FLOOR:+--floor "$FLOOR"}) ;;
  *) echo "STAGE $STAGE"; exit 2 ;;
esac
scripts/aeroenv.sh python -u tools/l5tw_t40_arbiter.py "${ARGS[@]}" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "end $(date -Is)"
