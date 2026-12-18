#!/bin/bash
# L5 T68 (odd/tasks/l5-two-way.md T68, S5 S11; README logs/l5_twoway/t68/README.md B3): the BEM as the instrument, tools/l5tw_t68_instrument.py `run` (static replay of the mean field of run 11790528 at 24 azimuths,
# V0 .. V5), imports aeroelast from the run's own src snapshot snap60 (the import proof is printed, exit 5 otherwise).  Needs logs/l5_twoway/t68/of_sets.json (tools/l5tw_t68_span.py openfast).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t68_instr --export=ALL,SETS="stored carrier_fo",TAG=all scripts/slurm/l5_t68_instrument.sbatch
# Output: logs/l5_twoway/t68/instrument_<TAG>.json and the job log logs/l5_twoway/t68/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t68/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SETS:=stored carrier_fo}" "${TAG:=all}" "${FOLLOW:=}" "${LAMBDAS:=}"   # LAMBDAS="0 0.25 0.5 0.75 1": item B, the partial-follower scan (README 6.2)
:   # FOLLOW=--follow: the post-hoc follow-on replay (README 2.8)
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t68/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} T68 instrument sets=[$SETS] start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
# shellcheck disable=SC2086
scripts/aeroenv.sh python -u tools/l5tw_t68_instrument.py run --run "$RUN" --snap-src "$SNAP/src" $FOLLOW ${LAMBDAS:+--lambdas $LAMBDAS} --sets $SETS --out logs/l5_twoway/t68/instrument_${TAG}.json 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "instrument rc $rc end $(date -Is)"
exit "$rc"
