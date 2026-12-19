#!/bin/bash
# L5 T75 (odd/tasks/l5-two-way.md T75, S5 S11; README logs/l5_twoway/t75/README.md 0.1, 1): the shell twin of run 11790528 under the T75 load cases (production, BeamDyn-axis components, unit tip loads, centrifugal state),
# rotating (K_eff) and parked (K), tools/l5tw_t75_twin.py solve, imported from the run's own snapshot snap60 (import proof, exit 5 otherwise).  Copy of scripts/slurm/l5_t68_twin.sbatch (not edited).
# Needs the fields of `tools/l5tw_t75_fields.py make` in $SCRATCH/l5_twoway/t75/fields.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t75_twin --export=ALL scripts/slurm/l5_t75_twin.sbatch
# Output: logs/l5_twoway/t75/twin_records.json; fields in $SCRATCH/l5_twoway/t75/twin; job log logs/l5_twoway/t75/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t75/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export TMPDIR=$SCRATCH/tmp/l5_t75/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t75/twin"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T75 shell twin start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -u tools/l5tw_t75_twin.py solve --run "$RUN" --snap "$SNAP" --fields-dir "$SCRATCH/l5_twoway/t75/fields" --scratch "$SCRATCH/l5_twoway/t75/twin" --out logs/l5_twoway/t75/twin_records.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "twin rc $rc end $(date -Is)"
exit "$rc"
