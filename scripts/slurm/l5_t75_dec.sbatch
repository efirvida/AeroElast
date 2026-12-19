#!/bin/bash
# L5 T75 (odd/tasks/l5-two-way.md T75, S5 S11; README logs/l5_twoway/t75/README.md 2, 0.5 item 4): the BEM as the instrument with the extra evaluations of D-M1 (V0, V1, V2, V3, V5 and the three leave-one-out variants at the load
# direction lambda 0 and 1), tools/l5tw_t75_dec.py run, imported from the run's own src snapshot snap60 (import proof printed, exit 5 otherwise).  Copy of scripts/slurm/l5_t68_instrument.sbatch (not edited).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t75_dec scripts/slurm/l5_t75_dec.sbatch
# Output: logs/l5_twoway/t75/dec_instrument.json and the job log logs/l5_twoway/t75/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t75/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t75/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
FILT='openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "job ${SLURM_JOB_ID:-login} T75 instrument start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILT"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t75_dec.py run --run "$RUN" --snap-src "$SNAP/src" --out logs/l5_twoway/t75/dec_instrument.json 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "instrument rc $rc end $(date -Is)"
exit "$rc"
