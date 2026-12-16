#!/bin/bash
# L5 T58 (odd/tasks/l5-two-way.md T58, S5 S11): the root axial resultant of the loads the production participant produces on the stored time-mean deformed state of run 11786724, key off / on,
# and the strip-level check of the slab scatter (tools/l5tw_t58_axial.py, pre-set reading in logs/l5_twoway/t58/README.md sections 4-5).  Builds the N20 participant (minutes), 8 BEM evaluations.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t58_axial scripts/slurm/l5_t58_axial.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t58/axial-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${RUN:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}"
export TMPDIR=$SCRATCH/tmp/l5_t58/axial-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) run=$RUN tree=$(git rev-parse --short HEAD)+working-tree"
scripts/aeroenv.sh python -u tools/l5tw_t58_axial.py --run "$RUN" --refs logs/l5_twoway/t52/static_group2.json --t57 logs/l5_twoway/t57axial/axial.json --out logs/l5_twoway/t58/axial.json 2>&1 \
  | grep -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "end $(date -Is)"
