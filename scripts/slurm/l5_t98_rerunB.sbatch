#!/bin/bash
# L5 T98, second job (logs/l5_twoway/t98/README_addendum2.md, hashed BEFORE this job): A (rerun, premise diagnostic and reproducibility) and the three B configurations with the corrected transform.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t98_rerunB scripts/slurm/l5_t98_rerunB.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t98/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t98 && sha256sum -c preset_sha256.txt addendum1_sha256.txt addendum2_sha256.txt) || { echo "T98 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t98/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T98 rerun start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); core sha $(sha256sum tools/l5tw_t98_core.py | cut -c1-16)"
shell() { # config [extra args]
  c=$1; shift
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -u tools/l5tw_t98_run.py shell --config "$c" --out logs/l5_twoway/t98/shell_$c.json "$@" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$c] /"
  echo "[$c] rc ${PIPESTATUS[0]}"
}
shell A &
shell B_all &
shell B_1m &
shell B_4m &
wait
echo "end $(date -Is)"
