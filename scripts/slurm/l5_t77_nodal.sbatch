#!/bin/bash
# L5 T77 (odd/tasks/l5-two-way.md T77, S5 S6 S11): D1-D3 in the NODAL definition for the N20 production run, tools/l5tw_t65_nodal.py `measure` + `flex` + `table`.  Unlike T68, the rigid twin, gates R / N and the lever block are those of the N20 RUN ITSELF
# (`measure` builds the production participant from the run's own case/fluid.yaml on the T69 snapshot shared with the N30 run, read only): T65's measure.json is the 11790528 run's block and is NOT used (the T68 defect of L181 (g)); same mesh here, but the T77 run has its own.  Every python imports aeroelast from the T69 snapshot (shared with the N30 run, read only)
# (import proof, exit 5 otherwise).  Needs the long read of the same run first (scripts/slurm/l5_t77_read.sbatch: its report.json is the CCBlade column's source).
#   STEP = all (measure + flex + table, default) | measure | flex | table
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t77_nodal --export=ALL,RUN=$SCRATCH/l5_twoway/t77/n20_sv_tight60_t77_kgu_false-<jobid> scripts/slurm/l5_t77_nodal.sbatch
#   (if `all` does not fit 19 min on N20: STEP=measure, STEP=flex, then STEP=table as three dev jobs, or the same on sequana_cpu --time=01:00:00)
# Output: logs/l5_twoway/t77/nodal/{measure.json,flex.json,table.md,table.json}; job log logs/l5_twoway/t77/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t77/job-%x-%j.out
set -uo pipefail
export PYTHONDONTWRITEBYTECODE=1   # the shared T69 snapshot is read only
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${RUN:?run dir}" "${SNAP:=$SCRATCH/tmp/l5_t69/snap}" "${STEP:=all}"
OUT=logs/l5_twoway/t77/nodal
: "${REPORT:=logs/l5_twoway/t77/long/report.json}"
: "${MEASURE:=$OUT/measure.json}"   # the N20 run's own rigid twin / gates / lever block (STEP=measure writes it)
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t77/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$OUT"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T77 nodal STEP=$STEP start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$F"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
grep -h "chord_divisions" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
rc=0
if [ "$STEP" = all ] || [ "$STEP" = measure ]; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py measure --run "$RUN" --out "$OUT/measure.json" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
if [ "$rc" -eq 0 ] && { [ "$STEP" = all ] || [ "$STEP" = flex ]; }; then
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py flex --run "$RUN" --out "$OUT/flex.json" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
if [ "$rc" -eq 0 ] && { [ "$STEP" = all ] || [ "$STEP" = table ]; }; then
  [ -s "$MEASURE" ] || { echo "$MEASURE absent: run STEP=measure first"; exit 2; }
  scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py table --run "$RUN" --measure "$MEASURE" --flex "$OUT/flex.json" --report "$REPORT" --out "$OUT" 2>&1 | grep --line-buffered -v -i "$F"; [ "${PIPESTATUS[0]}" -eq 0 ] || rc=1
fi
echo "end $(date -Is) rc $rc"
exit "$rc"
