#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t70/long/read_%x-%j.out
# L5 T70 (odd/tasks/l5-two-way.md T70, S5 S6 S11): the read of the finished N15 production run (60 s, ring estimator, follower off, corrected projector) against reference run 11790528 (N20, T64).  The T64 / T68 pipeline (scripts/slurm/l5_t61_read.sbatch,
# read tools unchanged) with: SNAP = the T69 snapshot (shared with the N30 run, read only), REF = 11790528, REFREPORT = logs/l5_twoway/t64/long/report.json, RIGID = the N15 CCBlade rigid twin of scripts/slurm/l5_t70_rigid.sbatch (logs/l5_twoway/t70/rigid_cone_N15_t70.json; mesh-independent integral,
# re-measured at N15), OUTDIR = logs/l5_twoway/t70/long.  The report tool keeps its principal label `n20` for 'the run read': in this OUTDIR it means the N15 run (the label is the tool's, not a mesh statement).
# usage (repo root, once the run is COMPLETED 0:0): ONE command
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t70_long --output=logs/l5_twoway/t70/long/read_%x-%j.out --export=ALL,RUN=$SCRATCH/l5_twoway/t70/n15_sv_tight60_t70_kgu_false-<jobid> scripts/slurm/l5_t70_read.sbatch
# steps (one job, N20 took 2:41): core (means.npz, 4 snapshots 54/56/58/60 s) -> spread -> health (health.py, analyze.py growth, cost.py, health_early.py) -> report -> table -> rebase.  STEP = main | core | spread | health | report | table | rebase.
set -u
export PYTHONDONTWRITEBYTECODE=1   # the shared T69 snapshot is read only
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:=main}" "${RUN:?run dir of the T70 run}" "${OUTDIR:=logs/l5_twoway/t70/long}"
# The working tree src may carry another writer's uncommitted edits: every python of this read imports aeroelast from the RUN's snapshot (proved below, exit 5 otherwise).
: "${SNAP:=$SCRATCH/tmp/l5_t69/snap}"
export PYTHONPATH=$SNAP/src
: "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"     # reference run: T64 run 11790528 (N20; the case differs only by chord_divisions)
# labels of the rebase table (T61 defaults; a T64 read passes its own OURS (no comma: --export splits on commas) and TITLE)
: "${OURS:=T70, N15, production}" "${TITLE:=# L5 T70: the rows of the N15 production run against the artefact-free OpenFAST references of T44 (stored references in the side columns; the N20 run 11790528 = logs/l5_twoway/t64/long/rebase/table.md)}"
: "${REFREPORT:=logs/l5_twoway/t64/long/report.json}"                    # its report (tools/l5tw_t5f_report.py, T64 read)
mkdir -p "$OUTDIR"
export TMPDIR=$SCRATCH/tmp/l5_t70/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
: "${RIGID:=logs/l5_twoway/t70/rigid_cone_N15_t70.json}"   # the N15 CCBlade rigid twin (scripts/slurm/l5_t70_rigid.sbatch, snapshot HEAD 1d906bfa, the T69 snapshot); must exist and carry 19803 nodes / 19843 elements (fluid coupling subset of N15, T18 gate)
[ -s "$RIGID" ] || { echo "rigid twin $RIGID absent: run scripts/slurm/l5_t70_rigid.sbatch first"; exit 2; }
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP of $RUN (reference $REF) start $(date -Is)"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF aeroelast', aeroelast.__file__, '| _aeroelast', _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 1)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot $SNAP: not reading"; exit 5; }
JID=${RUN##*-}; st=$(sacct -j "$JID" -X -n -P -o State,ExitCode 2>/dev/null | head -1)
[ "$st" = "COMPLETED|0:0" ] || { echo "job $JID is not COMPLETED 0:0 ($st): not reading it"; exit 2; }
grep -h "kg_use_deformed_coords\|chord_divisions" "$RUN/case/solid.yaml" "$RUN/case/fluid.yaml"; grep -o 'relative-convergence-measure limit="[^"]*" data="[A-Za-z]*"' "$RUN/case/precice-config.xml" | sort -u
grep -h "deformed_pre\|deformed_load\|twist_estimator" "$RUN/case/fluid.yaml"
echo "case diff against the reference case (run 11790528, N20; expect ONLY the chord_divisions line of fluid.yaml and of solid.yaml):"; diff -r "$REF/case" "$RUN/case" | head -n 12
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
