#!/bin/bash
# L5 T73 (odd/tasks/l5-two-way.md T68 follow-up, S5 S11; README logs/l5_twoway/t73/README.md): the effect of each RED row's own gap on D1-D3 and on rotor power / torque / thrust, tools/l5tw_t73_bands.py `run`
# (the static replay of the mean field of run 11790528 at 24 azimuths, one field at a time swapped to OpenFAST's q0 carrier; copy of the T68 instrument job, which is NOT edited), imports aeroelast from the run's own
# src snapshot snap60 (the import proof is printed, exit 5 otherwise).  Needs logs/l5_twoway/t68/of_sets.json (read only).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t73_bands --export=ALL,TAG=bands scripts/slurm/l5_t73_bands.sbatch
# Output: logs/l5_twoway/t73/<TAG>.json and the job log logs/l5_twoway/t73/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t73/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${TAG:=bands}"
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t73/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} T73 bands start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t73_bands.py run --run "$RUN" --snap-src "$SNAP/src" --out logs/l5_twoway/t73/${TAG}.json 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "bands rc $rc end $(date -Is)"
exit "$rc"
