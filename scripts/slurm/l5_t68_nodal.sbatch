#!/bin/bash
# L5 T68 (odd/tasks/l5-two-way.md T68, S5 S11): D1-D3 in the NODAL definition for one of the T68 coupled runs, tools/l5tw_t65_nodal.py `flex` + `table` with the rigid twin of T65 (logs/l5_twoway/t65/measure.json: the
# rigid state is the same for every variant, README logs/l5_twoway/t68/README.md 2.1 A4; the T65 gate R / N values are those of that file).  Every python imports aeroelast from the T68 snapshot (the run's own code;
# import proof, exit 5 otherwise).  Needs the long read of the same run first (scripts/slurm/l5_t61_read.sbatch with OUTDIR=logs/l5_twoway/t68/long_<variant>: its report.json is the CCBlade column's source).
#   STEP = all (flex + table, default) | flex | table | measure (the run's own rigid twin + gates R / N + lever block into $OUT/measure.json, ~4 min; README 8.2)
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t68_nodal_box --export=ALL,RUN=$SCRATCH/l5_twoway/t68/n20_sv_tight60_t68_box_kgu_false-<jobid>,VARIANT=box scripts/slurm/l5_t68_nodal.sbatch
# Output: logs/l5_twoway/t68/nodal_<VARIANT>/{flex.json,table.md,table.json}; job log logs/l5_twoway/t68/nodal_<VARIANT>/job-<name>-<jobid>.out is NOT used (#SBATCH --output cannot hold the variable): see logs/l5_twoway/t68/job-*.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t68/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${RUN:?run dir}" "${VARIANT:?box|follow|both|check}" "${SNAP:=$SCRATCH/tmp/l5_t68/snap}" "${STEP:=all}"
: "${REPORT:=logs/l5_twoway/t68/long_${VARIANT}/report.json}"
: "${MEASURE:=logs/l5_twoway/t65/measure.json}"   # T65's production measure (rigid twin, gates R / N, lever block); STEP=measure writes the run's own to $OUT/measure.json (T68 README 8.2)
OUT=logs/l5_twoway/t68/nodal_${VARIANT}
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t68/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$OUT"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T68 nodal VARIANT=$VARIANT STEP=$STEP start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$F"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || [ "$VARIANT" = check ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
rc=0
if [ "$STEP" = all ] || [ "$STEP" = flex ]; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py flex --run "$RUN" --out "$OUT/flex.json" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
if [ "$rc" -eq 0 ] && { [ "$STEP" = all ] || [ "$STEP" = table ]; }; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py table --run "$RUN" --measure "$MEASURE" --flex "$OUT/flex.json" --report "$REPORT" --out "$OUT" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
if [ "$rc" -eq 0 ] && [ "$STEP" = measure ]; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py measure --run "$RUN" --out "$OUT/measure.json" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
echo "end $(date -Is) rc $rc"
exit "$rc"
