#!/bin/bash
# L5 T68 (odd/tasks/l5-two-way.md T68, S5 S11; user request L177): the 60 s coupled N20 run of run 11790528 (T64, the corrected force projector) with ONE earlier diagnosis switched on, to re-measure it on the corrected projector.
#   VARIANT=box     bem.twist_estimator: box_skin          (T61's key)
#   VARIANT=follow  bem.deformed_load_direction: true      (T58 / T59's key)
#   VARIANT=both    both keys
# Everything else is the T64 60 s recipe unchanged (WF=false SV=true KGU=false CONVLIM=1e-6 N=20 CONE=true PRESWEEP=true, MAXT 60); the generator is scripts/slurm/l5_t64_tight.sbatch, executed from its FROZEN COPY inside the snapshot
# ($SNAP/scripts/slurm/, byte-identical to HEAD's): L166 / L175 recorded that a batch script edited on disk while it runs breaks the job after the simulation (bash reads by byte offset), so nothing the job executes is read from the working tree.
# The code is the snapshot of COMMITTED HEAD (`git archive HEAD src ...`), not the working tree, plus the .so of snap60 (md5 8d1ae33ad5c32e2b6310420b5b270fb6; crates/ is not part of this snapshot's change).  Its only difference to the src of run 11790528
# is output-only (logs/l5_twoway/t68/README.md section 3.1).  The in-job proof stops the run (exit 4) if the snapshot is not the one imported, the T64 projector is absent or the key(s) did not reach the participant's config;
# the case diff against run 11790528 stops it (exit 6) on any line that is not the key(s) of the variant.  DRYONLY=true stops after the proof and the case diff (login-node health look).  Not restart-safe.
# usage (repo root; choose the partition with fewer of your RUNNING jobs, about 4 running per partition, `--ntasks=N` only):
#   sbatch --partition=<sequana_cpu|sequana_cpu_bigmem> --ntasks=8 --time=12:00:00 --job-name=l5t68_box --export=ALL,VARIANT=box scripts/slurm/l5_t68_run.sbatch
#   DRYONLY on the login node:  VARIANT=box DRYONLY=true bash scripts/slurm/l5_t68_run.sbatch
# Output: $SCRATCH/l5_twoway/t68/n20_sv_tight60_t68_<variant>_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t68/run-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t68/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${VARIANT:?set VARIANT=box|follow|both}" "${DRYONLY:=false}"
: "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID   # one id for this script and the generator it calls (a login-node dry run has no job id)
: "${SNAP:=$SCRATCH/tmp/l5_t68/snap}" "${MAXT:=60}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
case "$VARIANT" in
  box)    TWEST_V=box_skin; FOLLOW_V=;;
  follow) TWEST_V=;         FOLLOW_V=true;;
  both)   TWEST_V=box_skin; FOLLOW_V=true;;
  *) echo "VARIANT=$VARIANT must be box, follow or both"; exit 2;;
esac
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in run 11790528
TIGHT=$SNAP/scripts/slurm/l5_t64_tight.sbatch
export SNAP WF=false MAXT SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight${MAXT}_t68_${VARIANT}_kgu_false N=20 CONE=true OUT=t68 DRY=false PRESWEEP=true TWEST=$TWEST_V FOLLOW=$FOLLOW_V
export TMPDIR=$SCRATCH/tmp/l5_t68/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T68 variant=$VARIANT start $(date -Is) snapshot=$SNAP max-time=$MAXT dryonly=$DRYONLY"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
[ -f "$TIGHT" ] || { echo "frozen generator $TIGHT absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5; frozen generator md5: $(md5sum "$TIGHT" | cut -c1-32)"
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID}
DRY=true bash "$TIGHT" || { echo "case generation failed"; exit 3; }
( cd "$RUN" && PYTHONPATH=$SNAP/src "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" "$VARIANT" > "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
import aeroelast, _aeroelast
from aeroelast.solvers.bem import fsi_participant as fp, force_projection as fpm
snap, variant = sys.argv[1], sys.argv[2]
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
bad = [m.__file__ for m in (aeroelast, _aeroelast, fp, fpm) if not m.__file__.startswith(snap)]
has = hasattr(fp.BEMFSIParticipant, "_integration_lengths") and hasattr(fpm, "ccblade_strip_lengths") and hasattr(fp.BEMFSIParticipant, "_applied_lengths")
est = fp.twist_estimator_mode(bem)
follow = bool(bem.get("deformed_load_direction", False))
want_est, want_follow = {"box": ("box_skin", False), "follow": ("ring", True), "both": ("box_skin", True)}[variant]
print("T68 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__)
print("T68 PROOF case bem keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_presweep", "deformed_load_direction", "twist_estimator")}, "-> estimator", est, "follow", follow, "T64 projector present", has)
if bad or not has or est != want_est or follow != want_follow:
    print("T68 PROOF FAILED", bad, has, est, follow, "wanted", want_est, want_follow); sys.exit(1)
print("T68 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T68 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T68 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "case diff against the reference case (run 11790528, T64); only the key line(s) of the variant may differ:"
diff -r "$REF/case" "$RUN/case" | tee "$RUN/case_diff_vs_t64.txt" | head -n 20
EXTRA=$(grep '^[<>]' "$RUN/case_diff_vs_t64.txt" | grep -v -E '^> +(twist_estimator: box_skin|deformed_load_direction: true)( |$)' | wc -l)
[ "$EXTRA" -eq 0 ] || { echo "case differs from run 11790528 in $EXTRA line(s) beyond the key(s) of the variant: the run is not started"; exit 6; }
echo "case diff OK: only the key line(s) of the variant"
if [ "$DRYONLY" = true ]; then echo "DRYONLY=true: stopped before the launch ($RUN)"; exit 0; fi
exec bash "$TIGHT"
