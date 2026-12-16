#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=03:00:00
#SBATCH --output=logs/l5_twoway/t56/%x-%j.out
# L5 T56 follow-up F3 (README F.3): the centrifugal TL ramp with saved states, tangent eigenvalues and the failing-step residual (tools/l5tw_t56_cf.py).
# usage (repo root): sbatch --partition=sequana_cpu --ntasks=8 --time=03:00:00 --job-name=t56_cf scripts/slurm/l5_t56_cf.sbatch
#   STAGE=restricted STATES=<dir of a previous run's states>: README F.3b (the tangent restricted to z >= 105 m).  TMPDIR and the state files are per-job directories under $SCRATCH/tmp/l5_t56, never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
export TMPDIR=$SCRATCH/tmp/l5_t56/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=${SLURM_NTASKS:-8} OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} cf T56 snapshot $SNAP start $(date -Is)"
if [ "${STAGE:-run}" = restricted ]; then
  : "${STATES:?directory of the saved states of a cf run}"
  ARGS=(restricted --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --snap "$SNAP" --states-dir "$STATES" ${ZMIN:+--zmin $ZMIN} ${ZMAX:+--zmax $ZMAX})
else
  ARGS=(run --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --snap "$SNAP" --workdir "$TMPDIR/states")
fi
scripts/aeroenv.sh python -u tools/l5tw_t56_cf.py "${ARGS[@]}" 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
# the exit status is the Python stage's (PIPESTATUS[0]), not the filter greps' (grep exits 1 when it keeps no line): a crashed stage must not leave the job COMPLETED 0:0
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
