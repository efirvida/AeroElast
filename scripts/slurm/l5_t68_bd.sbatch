#!/bin/bash
# L5 T68 item A (README 6.1): BeamDyn static, linear and nonlinear, under the mean nodal loads of run 11790528 (field t64) and of the T51 run (field t51, gate G-A2 against logs/l5_twoway/t53/bd.json),
# tools/l5tw_t68_bd.py run (T53's own recipe, the axial translation kept).  Needs the BeamDyn driver of the conda env `openfast` (path in l5_oneway_bd_parity.BEAMDYN) and the repository deck.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t68_bd scripts/slurm/l5_t68_bd.sbatch
# Output: logs/l5_twoway/t68/bd_t64.json; BeamDyn cases under $SCRATCH/l5_twoway/t68/bd (outside the repository); job log logs/l5_twoway/t68/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t68/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t68/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t68/bd"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T68 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD)"
ls -la /scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver
scripts/aeroenv.sh python -u tools/l5tw_t68_bd.py run --work "$SCRATCH/l5_twoway/t68/bd" --out logs/l5_twoway/t68/bd_t64.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "bd rc $rc end $(date -Is)"
exit "$rc"
