#!/bin/bash
# L5 T64 (parent decision 2): the load the last strips carried before / after the end-rule correction, rigid and at the T51 mean state (tools/l5tw_t64_tip.py) -> logs/l5_twoway/t64/tip.json
#   sbatch --partition=sequana_cpu --ntasks=4 --time=01:00:00 --job-name=l5t64_tip scripts/slurm/l5_t64_tip.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t64/tip-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t64/tip-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t64_tip.py --off "$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724" --out logs/l5_twoway/t64/tip.json 2>&1 | grep -v -i "$F"
rc=${PIPESTATUS[0]}
echo "tip exit: $rc"
echo "end $(date -Is)"
exit "$rc"
