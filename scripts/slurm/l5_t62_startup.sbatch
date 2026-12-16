#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t62/startup-%x-%j.out
# L5 T62 M2 (README addendum A1): the synthetic start-up replay (t = 0.01 .. 0.70 s) and the structural-velocity sweep of tools/l5tw_t62_startup.py.
# usage (repo root):  sbatch --partition=sequana_cpu_dev --ntasks=4 --job-name=t62_startup scripts/slurm/l5_t62_startup.sbatch
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${LABEL:=t59}" "${RUN:=$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095}"
export TMPDIR=$SCRATCH/tmp/l5_t62/startup-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) label=$LABEL run=$RUN tree=$(git rev-parse --short HEAD)+working-tree"
scripts/aeroenv.sh python -u tools/l5tw_t62_startup.py --run "$RUN" --census logs/l5_twoway/t62/census_$LABEL.npz --out logs/l5_twoway/t62/startup_$LABEL.json 2>&1 \
  | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "end $(date -Is)"
