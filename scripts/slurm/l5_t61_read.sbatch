#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t61/long/read_%x-%j.out
# L5 T61 read of the finished rerun with the box_skin twist estimator (bem.twist_estimator: box_skin, follower loads off; N20, kg false, 1e-6, structural velocity on, presweep on, 60 s) against reference run 11786724 (T51): the
# T51 pipeline (read tools unchanged) with reference = run 11786724; table = tools/l5tw_t46_frame_rerun.py table (default reading, whose T46 frame expectation block is NOT read for T61; 16 quantities with their classes, 1P, verdict rows against
# the stored OpenFAST references), rebase = tools/l5tw_t47_rebase.py on the new report (the same rows against the artefact-free q0 references of T47; its reference set is logs/l5_twoway/t51/rebase/table.md),
# (no axial step: follower loads are off in this run.)
# usage (repo root, once the run is COMPLETED 0:0): ONE command
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t61_main --export=ALL,RUN=$SCRATCH/l5_twoway/t61/n20_sv_tight60_box_kgu_false-<jobid> scripts/slurm/l5_t61_read.sbatch
# steps (all in one job, ~2-3 min): core (means.npz, 4 snapshots 54/56/58/60 s) -> spread -> health (health.py, analyze.py growth, cost.py, health_early.py) -> report (tools/l5tw_t5f_report.py, ONE run, stored rigid twin t23 N20)
# -> table -> rebase.  STEP = main | core | spread | health | report | table | rebase.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:=main}" "${RUN:?run dir of the T61 run}" "${OUTDIR:=logs/l5_twoway/t61/long}"
# The working tree src may carry another writer's uncommitted edits: every python of this read imports aeroelast from the RUN's snapshot (proved below, exit 5 otherwise).
: "${SNAP:=$SCRATCH/tmp/l5_t61long/snap}"
export PYTHONPATH=$SNAP/src
: "${REF:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}"     # reference run: T51 run 11786724 (same case without the twist_estimator line)
# labels of the rebase table (T61 defaults; a T64 read passes its own OURS (no comma: --export splits on commas) and TITLE)
: "${OURS:=T61, N20, bem.twist_estimator box_skin}" "${TITLE:=# L5 T61: the T61 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns; reference run 11786724 = logs/l5_twoway/t51/rebase/table.md)}"
: "${REFREPORT:=logs/l5_twoway/t51/report.json}"                         # its report (tools/l5tw_t5f_report.py, T51 read)
mkdir -p "$OUTDIR"
export TMPDIR=$SCRATCH/tmp/l5_t61long/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
RIGID=logs/l5_twoway/t23/rigid_cone_N20_t23.json   # the rigid twin of the reference report; re-measured on the snapshot in the run's proof line, equal to 1.9e-16 relative (README section 3)
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP of $RUN (reference $REF) start $(date -Is)"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF aeroelast', aeroelast.__file__, '| _aeroelast', _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 1)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot $SNAP: not reading"; exit 5; }
JID=${RUN##*-}; st=$(sacct -j "$JID" -X -n -P -o State,ExitCode 2>/dev/null | head -1)
[ "$st" = "COMPLETED|0:0" ] || { echo "job $JID is not COMPLETED 0:0 ($st): not reading it"; exit 2; }
grep -h "kg_use_deformed_coords\|chord_divisions" "$RUN/case/solid.yaml" "$RUN/case/fluid.yaml"; grep -o 'relative-convergence-measure limit="[^"]*" data="[A-Za-z]*"' "$RUN/case/precice-config.xml" | sort -u
grep -h "deformed_pre\|deformed_load\|twist_estimator" "$RUN/case/fluid.yaml"
echo "case diff against the reference case (T51 run 11786724; expect ONLY the added line 'twist_estimator: box_skin' of fluid.yaml):"; diff -r "$REF/case" "$RUN/case" | head -n 8
run_step() { case "$1" in
  core)
    scripts/aeroenv.sh python -u tools/l5tw_t5f_core.py "$RUN" $OUTDIR/means.npz 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  spread)
    scripts/aeroenv.sh python -u logs/l5_twoway/t23/sampling_spread.py "$RUN" $OUTDIR/spread.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  health)   # labels ref / head
    scripts/aeroenv.sh python -I logs/l5_twoway/t22/health.py ref="$REF" head="$RUN" --json $OUTDIR/health.json
    scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py --md $OUTDIR/growth.md --json $OUTDIR/growth.json ref="$REF" head="$RUN" | tail -n 30
    scripts/aeroenv.sh python -I logs/l5_twoway/t24/cost.py --json $OUTDIR/cost.json ref="$REF" head="$RUN"
    scripts/aeroenv.sh python -I logs/l5_twoway/t28/health_early.py "$RUN" "$REF" ;;
  report)   # the new run alone under the tool's principal label n20 (as the reference report), same rigid twin
    scripts/aeroenv.sh python -u tools/l5tw_t5f_report.py --out $OUTDIR/report --run n20="$RUN" --means n20=$OUTDIR/means.npz --rigid $RIGID 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  table)
    scripts/aeroenv.sh python tools/l5tw_t46_frame_rerun.py table --new-run "$RUN" --new-report $OUTDIR/report.json --ref-run "$REF" --ref-report "$REFREPORT" --out "$OUTDIR" --health $OUTDIR/health.json 2>&1 | grep -v -i "$FILT" ;;
  rebase)   # the same rows against the artefact-free q0 references (T47); stored references are in the table step
    scripts/aeroenv.sh python tools/l5tw_t47_rebase.py --report $OUTDIR/report.json --out $OUTDIR/rebase --ours "run ${RUN##*/} ($OURS)" --title "$TITLE" 2>&1 | grep -v -i "$FILT" | tail -n 40 ;;
  *) echo "unknown STEP=$1"; return 2 ;;
esac; }
declare -A OUT=([core]=means.npz [spread]=spread.json [health]=health.json [report]=report.json [table]=table.md [rebase]=rebase/table.md)
case "$STEP" in main) LIST="core spread health report table rebase" ;; *) LIST="$STEP" ;; esac
for s in $LIST; do   # a step "fails" if its product is missing or written before this step started (the tool pipes hide the exit codes)
  echo "== step $s $(date -Is)"; t0=$(date +%s); run_step $s
  [ -s "$OUTDIR/${OUT[$s]}" ] && [ "$(stat -c %Y "$OUTDIR/${OUT[$s]}")" -ge "$t0" ] || { echo "step $s FAILED: $OUTDIR/${OUT[$s]} not written"; exit 1; }
done
echo "end $(date -Is)"
# the log sits in OUTDIR only when the job was submitted with --output=$OUTDIR/read_%x-%j.out (the #SBATCH --output above is the T61 path); a missing log must not turn a finished read into exit 1
OUTF="$OUTDIR/read_${SLURM_JOB_NAME:-x}-${SLURM_JOB_ID:-x}.out"; if [ -f "$OUTF" ]; then echo "tracebacks in this log: $(grep -c Traceback "$OUTF")"; fi
exit 0
