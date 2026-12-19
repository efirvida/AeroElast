#!/bin/bash
# L5 T82 (README logs/l5_twoway/t82/README.md): BeamDyn standalone, the T68 chain (SONATA blade, field t64 = mean nodal loads of run 11790528), order_elem / refine / element-count variants of q0's discretisation,
# tools/l5tw_t82_disc.py run (V0 first: gates G-D1, G-D2; the other variants only if they pass).  Needs the BeamDyn driver of the conda env `openfast` and the repository deck.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t82_bd scripts/slurm/l5_t82_bd.sbatch
# Output: logs/l5_twoway/t82/bd_variants.json; BeamDyn cases under $SCRATCH/l5_twoway/t82/bd (outside the repository); job log logs/l5_twoway/t82/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t82/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t82/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t82/bd"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T82 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD)"
ls -la /scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver
scripts/aeroenv.sh python -u tools/l5tw_t82_disc.py run --work "$SCRATCH/l5_twoway/t82/bd" --out logs/l5_twoway/t82/bd_variants.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "bd rc $rc end $(date -Is)"
exit "$rc"
