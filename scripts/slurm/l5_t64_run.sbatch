#!/bin/bash
# L5 T64 (odd/tasks/l5-two-way.md T64, S5 S11): SHORT coupled N20 run of the T51 configuration (run 11786724) on the corrected force projector (the strip integration length is CCBlade's path weight, not the radial width), to see whether the
# implicit coupling stays "not worse than the reference" (logs/l5_twoway/t61/README.md section 7, the rule of T61: converged windows >= reference - 1, mean iterations <= 1.5 x the reference's, NaN 0, growth <= 1.001).
# T51 recipe unchanged: WF=false SV=true KGU=false CONVLIM=1e-6 N=20 CONE=true, deformed_presweep true written as in T51, MAXT = 10 s (1000 windows) by default, no twist_estimator, no follower key.  The generator is the COPY
# scripts/slurm/l5_t64_tight.sbatch (byte-identical to l5_t24_tight.sbatch, which job 11789299 is executing; not edited).  The code is a frozen COPY of the working tree src (T64 uncommitted) + the T34 .so (md5 below; the Rust tree
# is unchanged); the in-job proof stops the run (exit 4) if the snapshot is not the one imported or does not carry the T64 projector.  Not restart-safe (a requeue starts from t = 0).
# preparation (once, repo root):  S=$SCRATCH/tmp/l5_t64/snap; mkdir -p $S/src $S/tools $S/scripts && cp -r src/aeroelast $S/src/ && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t59/snap/src/_aeroelast/*.so $SCRATCH/tmp/l5_t59/snap/src/_aeroelast/__init__.py $S/src/_aeroelast/ \
#                                 && cp -r tools/l5tw_t5_cases $S/tools/ && cp -p scripts/aeroenv.sh $S/scripts/ && echo "HEAD $(git rev-parse HEAD) + uncommitted T64 working tree" > $S/COMMIT
# usage (repo root): sbatch --partition=sequana_cpu --nodes=1 --ntasks=8 --time=03:00:00 --job-name=l5t64_run scripts/slurm/l5_t64_run.sbatch
# 60 s run (T64 open check, same script, MAXT and SNAP set; TAG follows MAXT so the run directory says 60): MAXT=60 SNAP=$SCRATCH/tmp/l5_t64/snap60 sbatch --partition=<sequana_cpu|sequana_cpu_bigmem, fewer RUNNING jobs of the user> --ntasks=8 --time=12:00:00 --job-name=l5t64_run60 scripts/slurm/l5_t64_run.sbatch
#   health read of the 60 s run: tools/l5tw_t61_health.py --windows 6000 against run 11786724 (logs/l5_twoway/t64/README.md section M9).
# Output: $SCRATCH/l5_twoway/t64/n20_sv_tight10_t64_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t64/run-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t64/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${SNAP:=$SCRATCH/tmp/l5_t64/snap}" "${MAXT:=10}" "${REF:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}"
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so; crates/ unchanged by T64 (Python only)
export SNAP WF=false MAXT SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight${MAXT}_t64_kgu_false N=20 CONE=true OUT=t64 DRY=false PRESWEEP=true
export TMPDIR=$SCRATCH/tmp/l5_t64/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T64 short run start $(date -Is) snapshot=$SNAP max-time=$MAXT"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5"
grep -c "def _integration_lengths" "$SNAP/src/aeroelast/solvers/bem/fsi_participant.py" | sed 's/^/snapshot _integration_lengths definitions: /'
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID:-login$$}
DRY=true bash scripts/slurm/l5_t64_tight.sbatch || { echo "case generation failed"; exit 3; }
( cd "$RUN" && PYTHONPATH=$SNAP/src "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" > "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
import aeroelast, _aeroelast
from aeroelast.solvers.bem import fsi_participant as fp, force_projection as fpm
snap = sys.argv[1]
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
bad = [m.__file__ for m in (aeroelast, _aeroelast, fp, fpm) if not m.__file__.startswith(snap)]
has = hasattr(fp.BEMFSIParticipant, "_integration_lengths") and hasattr(fpm, "ccblade_strip_lengths")
print("T64 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__)
print("T64 PROOF case bem keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_presweep", "deformed_load_direction", "twist_estimator")}, "-> T64 projector present", has)
if bad or not has:
    print("T64 PROOF FAILED", bad, has); sys.exit(1)
print("T64 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T64 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T64 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "case diff against the reference case (run 11786724, T51): expect NONE or only keys the T58 / T61 snapshots default off:"; diff -r "$REF/case" "$RUN/case" | head -n 12
exec bash scripts/slurm/l5_t64_tight.sbatch
