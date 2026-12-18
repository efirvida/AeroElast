#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t71/read_%x-%j.out
# L5 T71 (odd/tasks/l5-two-way.md T71, S5 S11 S15): the read of the finished Zhou 0/0 N20 run (60 s, corrected projector, gravity ON).  The T32 read (logs/l5_twoway/t32/read.sbatch: core, health, report with --cone-deg 0, zhou) with:
#   SNAP = the T69 snapshot (the run's), every python imports aeroelast from it (proof, exit 5 otherwise); REF = the T32 run (same configuration, OLD projector, 4:42:10) as the health reference of tools/l5tw_t61_health.py (the rule of T61 / T69, unchanged),
#   RIGID = the rigid twin of THIS case (logs/l5_twoway/t71/rigid_zhou00_N20_t71.json, scripts/slurm/l5_t71_rigid.sbatch; must exist), zhou_read.py = logs/l5_twoway/t71/zhou_read.py (copy of T32's, the changes are in its docstring), OUTDIR = logs/l5_twoway/t71.
# No cross-application and no table / rebase step: the OpenFAST decks of those tools are for tilt -6 / precone -4 (the report tool's OpenFAST columns are for that case and are not read as references here).
# usage (repo root, once the run is COMPLETED 0:0 and the rigid twin exists): ONE command
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t71_read --output=logs/l5_twoway/t71/read_%x-%j.out --export=ALL,RUN=$SCRATCH/l5_twoway/t71/<tag>-<jobid> scripts/slurm/l5_t71_read.sbatch
#   one step by hand: ... --export=ALL,STEP=core|health|report|zhou,RUN=<run dir>
# STEP = all | core | health | report | zhou.   OUTDIR (default logs/l5_twoway/t71) is where the products go (a dry test points it elsewhere).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:=all}" "${RUN:?run dir of the T71 run}" "${OUTDIR:=logs/l5_twoway/t71}"
: "${SNAP:=$SCRATCH/tmp/l5_t69/snap}" "${REF:=$SCRATCH/l5_twoway/t32/n20_zhou00_grav_kgu_false-11782182}"
: "${RIGID:=logs/l5_twoway/t71/rigid_zhou00_N20_t71.json}"
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
mkdir -p "$OUTDIR"
export TMPDIR=$SCRATCH/tmp/l5_t71/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
[ -s "$RIGID" ] || { echo "rigid twin $RIGID absent: run scripts/slurm/l5_t71_rigid.sbatch first"; exit 2; }
export T71_RIGID=$RIGID
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP of $RUN (health reference $REF, rigid twin $RIGID) start $(date -Is)"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF aeroelast', aeroelast.__file__, '| _aeroelast', _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 1)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot $SNAP: not reading"; exit 5; }
JID=${RUN##*-}; st=$(sacct -j "$JID" -X -n -P -o State,ExitCode 2>/dev/null | head -1)
[ "$st" = "COMPLETED|0:0" ] || { echo "job $JID is not COMPLETED 0:0 ($st): not reading it"; exit 2; }
grep -h "kg_use_deformed_coords\|chord_divisions\|gravity:\|tilt:\|precone:\|cone_structure\|twist_feedback_scale\|deformed_pre" "$RUN/case/solid.yaml" "$RUN/case/fluid.yaml"; grep -o 'relative-convergence-measure limit="[^"]*" data="[A-Za-z]*"' "$RUN/case/precice-config.xml" | sort -u
echo "case diff against the T32 case (information; expect the deformed_presweep line and one template comment only):"; diff -r "$REF/case" "$RUN/case" | head -n 12
if [ -f "$RUN/bem_fsi_results/bem_root_failures.csv" ]; then echo "bem_root_failures.csv present: $(( $(wc -l < "$RUN/bem_fsi_results/bem_root_failures.csv") - 1 )) failure row(s) (header only = recorded, none)"; else echo "bem_root_failures.csv ABSENT: root-search status is 'not recorded', never zero (L179)"; fi
run_step() { case "$1" in
  core)
    scripts/aeroenv.sh python -u tools/l5tw_t5f_core.py "$RUN" $OUTDIR/means.npz 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  health)   # T61 / T69 health rule against the T32 run (exit 1 only for a converged CCBlade root-search failure inside 54-60 s; the file is written either way), then the T51 drift (t22/health.py), growth, cost, early-health script
    scripts/aeroenv.sh python -I tools/l5tw_t61_health.py --run "$RUN" --ref "$REF" --windows 6000 --out $OUTDIR/health_t61.json; echo "l5tw_t61_health exit $? (1 = a converged CCBlade root-search failure inside 54-60 s)"
    scripts/aeroenv.sh python -I logs/l5_twoway/t22/health.py ref="$REF" head="$RUN" --json $OUTDIR/health.json
    scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py --md $OUTDIR/growth.md --json $OUTDIR/growth.json ref="$REF" head="$RUN" | tail -n 30
    scripts/aeroenv.sh python -I logs/l5_twoway/t24/cost.py --json $OUTDIR/cost.json ref="$REF" head="$RUN"
    scripts/aeroenv.sh python -I logs/l5_twoway/t28/health_early.py "$RUN" "$REF" ;;
  report)   # integral means and deltas vs the T71 rigid twin, common reads (cone 0); its OpenFAST / deck columns are for tilt -6 / precone -4 and are not read as references
    scripts/aeroenv.sh python -u tools/l5tw_t5f_report.py --out $OUTDIR/report --run n20="$RUN" --means n20=$OUTDIR/means.npz --rigid $RIGID --cone-deg 0 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  zhou)     # Zhou Table 4 / 6 comparison, mapping, snapshot spread (reads report.json, means.npz, the run's snapshots), the T32 column
    scripts/aeroenv.sh python -u logs/l5_twoway/t71/zhou_read.py "$RUN" "$OUTDIR" "$REF" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  *) echo "unknown STEP=$1"; return 2 ;;
esac; }
declare -A OUT=([core]=means.npz [health]=health.json [report]=report.json [zhou]=zhou.md)
case "$STEP" in all) LIST="core health report zhou" ;; *) LIST="$STEP" ;; esac
for s in $LIST; do   # a step "fails" if its product is missing or written before this step started (the tool pipes hide the exit codes)
  echo "== step $s $(date -Is)"; t0=$(date +%s); run_step $s
  [ -s "$OUTDIR/${OUT[$s]}" ] && [ "$(stat -c %Y "$OUTDIR/${OUT[$s]}")" -ge "$t0" ] || { echo "step $s FAILED: $OUTDIR/${OUT[$s]} not written"; exit 1; }
done
echo "end $(date -Is)"
OUTF="$OUTDIR/read_${SLURM_JOB_NAME:-x}-${SLURM_JOB_ID:-x}.out"; if [ -f "$OUTF" ]; then echo "tracebacks in this log: $(grep -c Traceback "$OUTF")"; fi
exit 0
