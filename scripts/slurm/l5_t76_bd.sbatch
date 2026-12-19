#!/bin/bash
# L5 T76 (README logs/l5_twoway/t76/README.md 2-3): the BeamDyn side, tools/l5tw_t76_bd.py `run`: deck and SONATA blades, parked and rotating, the three nodal load fields written by scripts/slurm/l5_t76_shell.sbatch (TAG).
# The reproduction gate (SONATA, rotating, the run's loads against L180's BDlin) runs first (exit 4 on failure).  Needs the BeamDyn driver of the conda env `openfast` and the repository deck.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t76_bd --export=ALL,TAG=m5 scripts/slurm/l5_t76_bd.sbatch
# Output: logs/l5_twoway/t76/bd_<TAG>.json; BeamDyn cases under $SCRATCH/l5_twoway/t76/bd_<TAG> (outside the repository); job log logs/l5_twoway/t76/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t76/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${TAG:=m5}"
export TMPDIR=$SCRATCH/tmp/l5_t76/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t76/bd_$TAG"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T76 BeamDyn TAG=$TAG start $(date -Is); tree $(git rev-parse --short HEAD)"
ls -la /scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver
scripts/aeroenv.sh python -u tools/l5tw_t76_bd.py run --fields-dir "$SCRATCH/l5_twoway/t76/$TAG" --work "$SCRATCH/l5_twoway/t76/bd_$TAG" --out "logs/l5_twoway/t76/bd_${TAG}.json" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "bd rc $rc end $(date -Is)"
exit "$rc"
