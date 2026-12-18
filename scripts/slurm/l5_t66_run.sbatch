#!/bin/bash
# L5 T66 (odd/tasks/l5-two-way.md T66, S5 S11): SHORT coupled start-up run (MAXT = 0.6 s, 60 windows) of the T51 / T64 configuration on a frozen COPY of the T66 working tree, to see the per-window
# CCBlade root-search record (bem_fsi_results/bem_root_failures.csv and the `root search failed` log lines) appear at t = 0.14-0.48 s (L170: the start-up failures of runs 11789095 / 11786724) and the health
# check read it.  Everything else is l5_t64_run.sbatch's recipe unchanged (case generator scripts/slurm/l5_t64_tight.sbatch, not edited); only the snapshot proof asks for `_record_root_failures`.
# preparation (once, repo root):  S=$SCRATCH/tmp/l5_t66/snap; mkdir -p $S/src $S/tools $S/scripts && cp -r src/aeroelast $S/src/ && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t64/snap/src/_aeroelast/*.so $SCRATCH/tmp/l5_t64/snap/src/_aeroelast/__init__.py $S/src/_aeroelast/
#                                 && cp -r tools/l5tw_t5_cases $S/tools/ && cp -p scripts/aeroenv.sh $S/scripts/ && echo "HEAD $(git rev-parse HEAD) + uncommitted T66 working tree" > $S/COMMIT
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=l5t66_run scripts/slurm/l5_t66_run.sbatch
# Output: $SCRATCH/l5_twoway/t66/n20_sv_tight0.6_t66_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t66/run-<name>-<jobid>.out.  Not restart-safe.
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t66/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${SNAP:=$SCRATCH/tmp/l5_t66/snap}" "${MAXT:=0.6}" "${REF:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}"
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so; crates/ unchanged by T66 (Python only)
export SNAP WF=false MAXT SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight${MAXT}_t66_kgu_false N=20 CONE=true OUT=t66 DRY=false PRESWEEP=true
export TMPDIR=$SCRATCH/tmp/l5_t66/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T66 short run start $(date -Is) snapshot=$SNAP max-time=$MAXT"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5"
grep -c "def _record_root_failures" "$SNAP/src/aeroelast/solvers/bem/fsi_participant.py" | sed 's/^/snapshot _record_root_failures definitions: /'
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID:-login$$}
DRY=true bash scripts/slurm/l5_t64_tight.sbatch || { echo "case generation failed"; exit 3; }
( cd "$RUN" && PYTHONPATH=$SNAP/src "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" > "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
import aeroelast, _aeroelast
from aeroelast.solvers.bem import fsi_participant as fp, force_projection as fpm
snap = sys.argv[1]
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
bad = [m.__file__ for m in (aeroelast, _aeroelast, fp, fpm) if not m.__file__.startswith(snap)]
has = hasattr(fp.BEMFSIParticipant, "_record_root_failures") and hasattr(fpm, "ccblade_strip_lengths")
print("T66 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__)
print("T66 PROOF case bem keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_presweep", "deformed_load_direction", "twist_estimator")}, "-> T66 record present", has)
if bad or not has:
    print("T66 PROOF FAILED", bad, has); sys.exit(1)
print("T66 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T66 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T66 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "case diff against the reference case (run 11786724, T51): expect NONE or only keys the T58 / T61 snapshots default off:"; diff -r "$REF/case" "$RUN/case" | head -n 12
exec bash scripts/slurm/l5_t64_tight.sbatch
