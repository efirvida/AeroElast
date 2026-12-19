#!/bin/bash
# L5 T76 (README logs/l5_twoway/t76/README.md 3, R-4): the T68 instrument (tools/l5tw_t76_instrument.py `run`, a copy of the T68 instrument whose only change is the free `--sets`) on the sets t76_deck and t76_sonata of logs/l5_twoway/t76/of_sets_t76.json
# (tools/l5tw_t76_read.py sens-sets: the carrier_fo set with its FLAP channel replaced by BeamDyn linear, rotating, the run's loads).  Same recipe as scripts/slurm/l5_t68_instrument.sbatch (copied, not edited): snapshot
# snap60 import proof, run state check, 24 azimuths of the mean field, nodal definition.  V0 (our field) and V2_flap are the two variants read (tools/l5tw_t76_read.py `report --instrument`).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t76_instr --export=ALL scripts/slurm/l5_t76_instrument.sbatch
# Output: logs/l5_twoway/t76/instrument_t76.json and the job log logs/l5_twoway/t76/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t76/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t76/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
FILT='openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "job ${SLURM_JOB_ID:-login} T76 instrument start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILT"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t76_instrument.py run --run "$RUN" --snap-src "$SNAP/src" --of logs/l5_twoway/t76/of_sets_t76.json --sets t76_deck t76_sonata --out logs/l5_twoway/t76/instrument_t76.json 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "instrument rc $rc end $(date -Is)"
exit "$rc"
