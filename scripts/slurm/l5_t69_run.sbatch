#!/bin/bash
# L5 T69 (odd/tasks/l5-two-way.md T69, S5 S6 S11; user decision L182): the 60 s coupled run of the PRODUCTION case at N30, on the corrected force projector, to be set against run 11790528 (N20, T64) row by row.
# The case is that of run 11790528 with ONE difference, the chord division count (chord_divisions 20 -> 30 in fluid.yaml and solid.yaml): WF=false SV=true KGU=false CONVLIM=1e-6 CONE=true PRESWEEP=true, twist estimator ring (no TWEST), follower
# load direction off (no FOLLOW), web_min_thickness 0.001, tip cap default, MAXT 60.  The generator is scripts/slurm/l5_t64_tight.sbatch, executed from its FROZEN COPY inside the snapshot ($SNAP/scripts/slurm/, byte-identical to HEAD's): L166 / L175 recorded
# that a batch script edited on disk while it runs breaks the job after the simulation (bash reads by byte offset), so nothing the job executes is read from the working tree.
# The code is the snapshot of COMMITTED HEAD (`git archive HEAD src tools/l5tw_t5_cases scripts/aeroenv.sh scripts/slurm/l5_t64_tight.sbatch`), plus the .so of snap60 (md5 8d1ae33ad5c32e2b6310420b5b270fb6, the one of run 11790528 and of the T68 runs; HEAD has no crates/ change since).
# The in-job proof stops the run (exit 4) if the snapshot is not the one imported, the T64 projector or the T66 root-search record is absent, or the estimator / follower keys are not ring / off; it prints the mesher of the fluid and the solid
# (GmshBladeMesh.describe(), the configuration the code builds) and the environment variables that could reach the mesher.  The case diff against run 11790528 stops the run (exit 6) on any line that is not the chord_divisions line of
# fluid.yaml / solid.yaml.  DRYONLY=true stops after the proof and the case diff (login-node look).  Not restart-safe (a requeue starts from t = 0).
# usage (repo root; choose the partition with fewer of your RUNNING jobs, about 4 running per partition, `--ntasks=N` only):
#   sbatch --partition=<sequana_cpu|sequana_cpu_bigmem> --ntasks=8 --time=14:00:00 --job-name=l5t69_n30 scripts/slurm/l5_t69_run.sbatch
#   DRYONLY on the login node:  DRYONLY=true bash scripts/slurm/l5_t69_run.sbatch
# Output: $SCRATCH/l5_twoway/t69/n30_sv_tight60_t69_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t69/run-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t69/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${DRYONLY:=false}"
: "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID   # one id for this script and the generator it calls (a login-node dry run has no job id)
: "${SNAP:=$SCRATCH/tmp/l5_t69/snap}" "${MAXT:=60}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in run 11790528
TIGHT=$SNAP/scripts/slurm/l5_t64_tight.sbatch
export SNAP WF=false MAXT SV=true KGU=false CONVLIM=1e-6 TAG=n30_sv_tight${MAXT}_t69_kgu_false N=30 CONE=true OUT=t69 DRY=false PRESWEEP=true TWEST= FOLLOW=
export TMPDIR=$SCRATCH/tmp/l5_t69/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T69 N30 start $(date -Is) snapshot=$SNAP max-time=$MAXT dryonly=$DRYONLY"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
[ -f "$TIGHT" ] || { echo "frozen generator $TIGHT absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5; frozen generator md5: $(md5sum "$TIGHT" | cut -c1-32)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID}
DRY=true bash "$TIGHT" || { echo "case generation failed"; exit 3; }
( cd "$RUN" && PYTHONPATH=$SNAP/src "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" > "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
import aeroelast, _aeroelast
from aeroelast.solvers.bem import fsi_participant as fp, force_projection as fpm
from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
snap = sys.argv[1]
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
bad = [m.__file__ for m in (aeroelast, _aeroelast, fp, fpm) if not m.__file__.startswith(snap)]
has_t64 = hasattr(fp.BEMFSIParticipant, "_integration_lengths") and hasattr(fpm, "ccblade_strip_lengths") and hasattr(fp.BEMFSIParticipant, "_applied_lengths")
has_t66 = hasattr(fp.BEMFSIParticipant, "_record_root_failures") and hasattr(fp.BEMFSIParticipant, "_init_root_failure_csv")
est = fp.twist_estimator_mode(bem)
follow = bool(bem.get("deformed_load_direction", False))
print("T69 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__)
print("T69 PROOF case bem keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep", "deformed_load_direction", "twist_estimator", "cone_structure", "wall_flow_realisation")},
      "-> estimator", est, "follow", follow, "| T64 projector present", has_t64, "| T66 root-search record present", has_t66)
sizes = {}
for who in ("fluid", "solid"):
    p = yaml.safe_load(open("case/%s.yaml" % who))["mesh"]["generator"]["params"]
    m = gmsh_blade_from_config(p["yaml_file"], p, default_skin="oml")
    sizes[who] = m.chord_divisions
    print("T69 PROOF %s mesher params %s -> %s" % (who, p, m.describe()))
ok = not bad and has_t64 and has_t66 and est == "ring" and not follow and sizes == {"fluid": 30.0, "solid": 30.0}
if not ok:
    print("T69 PROOF FAILED", bad, has_t64, has_t66, est, follow, sizes); sys.exit(1)
print("T69 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T69 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T69 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "case diff against the reference case (run 11790528, N20); only the chord_divisions line of fluid.yaml and solid.yaml may differ:"
diff -r "$REF/case" "$RUN/case" | tee "$RUN/case_diff_vs_t64.txt" | head -n 20
EXTRA=$(grep '^[<>]' "$RUN/case_diff_vs_t64.txt" | grep -v -E '^[<>] +chord_divisions: (20|30)( |$)' | wc -l)
NCD=$(grep -c -E '^> +chord_divisions: 30( |$)' "$RUN/case_diff_vs_t64.txt")
[ "$EXTRA" -eq 0 ] && [ "$NCD" -eq 2 ] || { echo "case differs from run 11790528 in $EXTRA line(s) beyond chord_divisions (or chord_divisions 30 lines = $NCD, expected 2): the run is not started"; exit 6; }
echo "case diff OK: only chord_divisions 20 -> 30 in fluid.yaml and solid.yaml"
if [ "$DRYONLY" = true ]; then echo "DRYONLY=true: stopped before the launch ($RUN)"; exit 0; fi
exec bash "$TIGHT"
