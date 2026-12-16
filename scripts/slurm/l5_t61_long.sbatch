#!/bin/bash
# L5 T61 (odd/tasks/l5-two-way.md T61, S5 S11): coupled rated two-way rerun, N20, 60 s, with bem.twist_estimator: box_skin (the skin between the outer shear-web junctions, ring fallback; NOT the T53 box) and
# follower loads OFF, so that the estimator effect is measured alone.  The T51 recipe (run 11786724, the reference) with ONE difference: the line `twist_estimator: box_skin` under bem: of fluid.yaml
# (TWEST=box_skin, the default-off variable of scripts/slurm/l5_t24_tight.sbatch; solid.yaml and precice-config.xml are byte-identical to T51's).  The source tree differs from T51's snapshot by construction
# (commit COMMIT_EXPECTED instead of 4e8b57f4: the src difference is the default flip of the presweep key, T58's key, T61's key, none of which is on or off differently in this case's fluid.yaml except T61's).
# This wrapper (1) checks the snapshot's .so md5 and COMMIT, (2) generates the case (DRY) and runs the in-job proof from the run directory: imports from the snapshot, CCBlade precone +4 / tilt +6, the rigid twin against
# the stored T23 record, the presweep path (tools/l5tw_t46_frame_rerun.py proof --require-presweep) and that the case's bem block selects box_skin and the participant class knows the key; it stops the job BEFORE the
# long run if any of it fails (exit 4).  Not restart-safe, as T34 / T46 / T51 / T59: a requeue or a time-out starts from t = 0.
# usage (repo root; COMMIT = the commit the parent makes; the snapshot is made by the one-line preparation command of logs/l5_twoway/t61/README_run.md section 5):
#   sbatch --partition=<sequana_cpu|sequana_cpu_bigmem> --ntasks=8 --nodes=1 --time=14:00:00 --job-name=l5t61_n20_box --export=ALL,SNAP=$SNAP,COMMIT_EXPECTED=<commit hash> scripts/slurm/l5_t61_long.sbatch
# Output: $SCRATCH/l5_twoway/t61/n20_sv_tight60_box_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t61/long-run-%x-%j.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t61/long-run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${SNAP:=$SCRATCH/tmp/l5_t61long/snap}" "${COMMIT_EXPECTED:?set COMMIT_EXPECTED to the commit the snapshot was archived from}"
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so; the Rust tree 593ad63d is unchanged by T58-T61 (Python only)
# T51's variables, unchanged except SNAP, OUT, TAG and TWEST
export SNAP WF=false MAXT=60 SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight60_box_kgu_false N=20 CONE=true OUT=t61 DRY=false PRESWEEP=true TWEST=box_skin
export TMPDIR=$SCRATCH/tmp/l5_t61long/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T61 long run start $(date -Is) snapshot=$SNAP"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
grep -q "$COMMIT_EXPECTED" "$SNAP/COMMIT" || { echo "snapshot is not commit $COMMIT_EXPECTED"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T61): $SO_MD5"
# 1) the case, exactly as T51 generated it plus TWEST=box_skin (DRY: nothing is launched), then the proof from inside the run directory
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID:-login$$}
DRY=true bash scripts/slurm/l5_t24_tight.sbatch || { echo "case generation failed"; exit 3; }
( cd "$RUN" && PYTHONPATH=$SNAP/src "$REPO/scripts/aeroenv.sh" python -u "$REPO/tools/l5tw_t46_frame_rerun.py" proof case/fluid.yaml --snap "$SNAP" --label T61 --require-presweep > "$RUN/proof.out" 2>&1 )
PROOF_RC=$?
( cd "$RUN" && PYTHONPATH=$SNAP/src "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" >> "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
from aeroelast.solvers.bem import fsi_participant as fp
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
mode = fp.twist_estimator_mode(bem)
print("T61 PROOF estimator: case bem keys", {k: bem.get(k) for k in ("deformed_twist", "deformed_presweep", "deformed_load_direction", "twist_estimator")}, "-> twist_estimator_mode", mode, "from", fp.__file__)
if mode != "box_skin" or not fp.__file__.startswith(sys.argv[1]) or bem.get("deformed_load_direction", False):
    print("T61 PROOF estimator FAILED"); sys.exit(1)
print("T61 PROOF estimator OK (key on, follower loads off)")
PY
)
PROOF2_RC=$?
grep 'T61 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] && [ "$PROOF2_RC" -eq 0 ] || { echo "T61 PROOF failed (rc $PROOF_RC / $PROOF2_RC): the long run is not started"; exit 4; }
# 2) the run itself: the generator script, unchanged apart from the TWEST knob
exec bash scripts/slurm/l5_t24_tight.sbatch
