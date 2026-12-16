#!/bin/bash
# L5 T61 (S5 S11): the twist per estimator and the static one-pass BEM thrust / torque / power on the time-mean deformed state of run 11786724 (tools/l5tw_t61_onepass.py; README section 6),
# The code is the working tree src (T61 uncommitted).
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=l5t61_onepass scripts/slurm/l5_t61_onepass.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t61/onepass-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t61/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$PWD/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} tree $(git rev-parse --short HEAD) (changed src paths: $(git status --short -- src crates | wc -l)) start $(date -Is)"
echo "README (pre-run text) md5: $(md5sum logs/l5_twoway/t61/README.md)"
scripts/aeroenv.sh python -u tools/l5tw_t61_onepass.py --out logs/l5_twoway/t61/onepass.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "python exit ${PIPESTATUS[0]}"
echo "end $(date -Is)"
