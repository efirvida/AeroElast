#!/bin/bash
# L5 T75 (odd/tasks/l5-two-way.md T75, S5 S11; README logs/l5_twoway/t75/README.md 0.1, 1): BeamDyn (SONATA blade, T53's recipe) under the T75 load cases, rotating and parked, at the load scales of G-N1, and with the flap stiffness
# scaled to the shell's tip flap (H-F), tools/l5tw_t75_bd.py run.  Copy of scripts/slurm/l5_t68_bd.sbatch (not edited).  Needs the fields of `tools/l5tw_t75_fields.py make` in $SCRATCH/l5_twoway/t75/fields and the BeamDyn driver of the
# conda env `openfast` (path in l5_oneway_bd_parity.BEAMDYN).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t75_bd scripts/slurm/l5_t75_bd.sbatch
# Output: logs/l5_twoway/t75/bd_cases.json; BeamDyn cases under $SCRATCH/l5_twoway/t75/bd (outside the repository); job log logs/l5_twoway/t75/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t75/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t75/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t75/bd"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T75 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD)"
ls -la /scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver
scripts/aeroenv.sh python -u tools/l5tw_t75_bd.py run --fields-dir "$SCRATCH/l5_twoway/t75/fields" --work "$SCRATCH/l5_twoway/t75/bd" --out logs/l5_twoway/t75/bd_cases.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "bd rc $rc end $(date -Is)"
exit "$rc"
