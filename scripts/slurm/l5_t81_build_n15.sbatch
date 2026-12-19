#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t81/%x-%j.out
# L5 T81 (odd/tasks/l5-two-way.md T78 / L193 (2); logs/l5_twoway/t81/README.md): the ring / edge structure of the N15 mesh (run 11792236), the production participant of the run's own case, NO solve.
# usage (repo root):  sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t81_build_n15 scripts/slurm/l5_t81_build_n15.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t81, never cleaned here.  The snapshot is READ ONLY (the N30 / N15 runs' snapshot, HEAD 1d906bfa); no bytecode is written into it.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${RUN:=$SCRATCH/l5_twoway/t70/n15_sv_tight60_t70_kgu_false-11792236}" "${SNAP:=$SCRATCH/tmp/l5_t69/snap}"
export TMPDIR=$SCRATCH/tmp/l5_t81/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} RUN=$RUN snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t81_ring_sampling.py build-n15 --run "$RUN" --snap "$SNAP" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "end $(date -Is)"
