#!/bin/bash
# Nonlinear static of the real blade (logs/nl_blade/PRESET.md, tools/nlblade_march.py). Restartable: resubmit the same line to continue.
#   sbatch --partition=<p> --ntasks=8 --time=8:00:00 --export=ALL,TAG=n20 scripts/slurm/nlblade.sbatch
#   both loads in proportion (PRESET_2.md): --export=ALL,TAG=n20,EXTRA=--together,WORK=$SCRATCH/nl_blade/n20_together
#SBATCH --job-name=nlblade
#SBATCH --output=logs/nl_blade/march-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
SNAP=$SCRATCH/tmp/l5_t126/snap; : "${SLURM_JOB_ID:=login$$}" "${BUDGET:=26000}" "${WORK:=$SCRATCH/nl_blade/${TAG:?n20 or n30}}"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot differs from its SHA256"; exit 2; }
( cd logs/nl_blade && sha256sum --quiet -c preset_sha256.txt preset2_sha256.txt ) || exit 2
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 TMPDIR=$SCRATCH/tmp/nlblade-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=${SLURM_NTASKS:-4} OPENBLAS_NUM_THREADS=4
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
echo "TAG $TAG WORK $WORK snapshot $(cat "$SNAP/COMMIT") start $(date -Is)"
scripts/aeroenv.sh python -u tools/nlblade_march.py --tag "$TAG" --work "$WORK" --budget-s "$BUDGET" ${EXTRA:-} 2>&1 | grep --line-buffered -vi 'openib\|mlx5\|cables\|subnet\|Local \|^---\|ignored for this job\|them)\.\|no active\|^\s*$'
rc=${PIPESTATUS[0]}; echo "rc $rc end $(date -Is)"; exit "$rc"
