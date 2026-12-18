#!/bin/bash
# L5 T65 (odd/tasks/l5-two-way.md T65, S5 S11): D1-D3 as nodal resultants at the deformed positions on the corrected projector (tools/l5tw_t65_nodal.py; README logs/l5_twoway/t65/README.md).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t65_meas --export=ALL,STEP=measure scripts/slurm/l5_t65_nodal.sbatch
#   STEP = measure (rigid twin + nodal-lever offset; builds the N20 participant) | flex (gate G1' on the stored nodal forces) | table (pure; on the login node) | all (measure, flex, table).
# Every python imports aeroelast from the T64 run's own src snapshot (the run's code, the corrected projector); the import proof is printed and exit 5 if it is not that tree.
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t65/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:=all}"
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
OUT=logs/l5_twoway/t65
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t65/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$OUT"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 1)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
rc=0
run_step() {   # the python's own exit status, not the filter's (T64 review R3-002)
  case "$1" in
    measure) scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py measure --run "$RUN" --out $OUT/measure.json 2>&1 | grep --line-buffered -v -i "$F"; return "${PIPESTATUS[0]}" ;;
    flex)    scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py flex --run "$RUN" --out $OUT/flex.json 2>&1 | grep --line-buffered -v -i "$F"; return "${PIPESTATUS[0]}" ;;
    table)   scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py table --run "$RUN" --measure $OUT/measure.json --flex $OUT/flex.json --out $OUT 2>&1 | grep --line-buffered -v -i "$F"; return "${PIPESTATUS[0]}" ;;
    *) echo "unknown STEP $1"; return 2 ;;
  esac
}
case "$STEP" in all) LIST="measure flex table" ;; *) LIST="$STEP" ;; esac
for s in $LIST; do
  echo "== step $s $(date -Is)"; run_step "$s"; r=$?
  [ "$r" -eq 0 ] || { echo "step $s FAILED rc $r"; rc=1; break; }
done
echo "end $(date -Is) rc $rc"
exit "$rc"
