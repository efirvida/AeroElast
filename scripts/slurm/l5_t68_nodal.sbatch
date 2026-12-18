#!/bin/bash
# L5 T68 (odd/tasks/l5-two-way.md T68, S5 S11): D1-D3 in the NODAL definition for one of the T68 coupled runs, tools/l5tw_t65_nodal.py `measure` + `flex` + `table`.  Every python imports aeroelast from the T68 snapshot (the run's own code;
# import proof, exit 5 otherwise).  Needs the long read of the same run first (scripts/slurm/l5_t61_read.sbatch with OUTDIR=logs/l5_twoway/t68/long_<variant>: its report.json is the CCBlade column's source).
#   STEP = all (measure + flex + table, default) | measure (the run's own rigid twin + gates R / N + lever block into $OUT/measure.json, ~4 min; README 8.2) | flex | table
# `table` reads MEASURE: by default the run's OWN $OUT/measure.json, and it refuses (exit 2) when that file does not exist.  T65's measure (production's rigid twin, gates R / N, lever block: logs/l5_twoway/t65/measure.json) copies
# production's lever block into the run's table (README 8.2: the same Qr in four tables); it is used only when MEASURE is given explicitly (the VARIANT=check reproduction of T65's table), never by default.  As scripts/slurm/l5_t69_nodal.sbatch.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t68_nodal_box --export=ALL,RUN=$SCRATCH/l5_twoway/t68/n20_sv_tight60_t68_box_kgu_false-<jobid>,VARIANT=box scripts/slurm/l5_t68_nodal.sbatch
# Output: logs/l5_twoway/t68/nodal_<VARIANT>/{flex.json,table.md,table.json}; job log logs/l5_twoway/t68/nodal_<VARIANT>/job-<name>-<jobid>.out is NOT used (#SBATCH --output cannot hold the variable): see logs/l5_twoway/t68/job-*.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t68/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${RUN:?run dir}" "${VARIANT:?box|follow|both|check}" "${SNAP:=$SCRATCH/tmp/l5_t68/snap}" "${STEP:=all}"
: "${REPORT:=logs/l5_twoway/t68/long_${VARIANT}/report.json}"
OUT=logs/l5_twoway/t68/nodal_${VARIANT}
: "${MEASURE:=$OUT/measure.json}"   # the run's own rigid twin / gates / lever block (STEP=measure writes it); an explicit MEASURE=<path> overrides (T68 README 8.2)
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
if [ "$STEP" = measure ] || { [ "$STEP" = all ] && [ "$MEASURE" = "$OUT/measure.json" ]; }; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py measure --run "$RUN" --out "$OUT/measure.json" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
if [ "$rc" -eq 0 ] && { [ "$STEP" = all ] || [ "$STEP" = flex ]; }; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py flex --run "$RUN" --out "$OUT/flex.json" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
if [ "$rc" -eq 0 ] && { [ "$STEP" = all ] || [ "$STEP" = table ]; }; then
  [ -s "$MEASURE" ] || { echo "$MEASURE absent: run STEP=measure first (or give MEASURE=<path> explicitly): the default T65 measure carried production's lever block into the run's table (README 8.2)"; exit 2; }
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py table --run "$RUN" --measure "$MEASURE" --flex "$OUT/flex.json" --report "$REPORT" --out "$OUT" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
echo "end $(date -Is) rc $rc"
exit "$rc"
