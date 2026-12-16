#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=01:00:00
#SBATCH --output=logs/l5_twoway/t56/%x-%j.out
# L5 T56 follow-up F (README F.1 / F.2 / F.4): the centrifugal pre-stress ours vs ccx, linear buckling, K_G-scale scan (tools/l5tw_t56_kg.py).
# usage (repo root): sbatch --partition=sequana_cpu --ntasks=8 --time=01:00:00 --job-name=t56_kg scripts/slurm/l5_t56_kg.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t56 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
export TMPDIR=$SCRATCH/tmp/l5_t56/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} kg T56 snapshot $SNAP start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t56_kg.py run --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --like logs/l5_twoway/t51/means.npz --snap "$SNAP" \
  --t40-dat $SCRATCH/tmp/l5_t40/ccx_n20/t40.dat ${F1ONLY:+--f1-only} ${SCANONLY:+--scan-only --scales $SCANONLY} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
# the exit status is the Python stage's (PIPESTATUS[0]), not the filter greps' (grep exits 1 when it keeps no line): a crashed stage must not leave the job COMPLETED 0:0
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
