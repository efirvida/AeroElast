#!/bin/bash
# L5 T77 (odd/tasks/l5-two-way.md T77, S5 S6 S11; user request "entonces porque no estamos corriendo todo"): a SECOND 60 s coupled run of the PRODUCTION case at N20 on the corrected force projector, on the SAME snapshot the N15 (11792236) and N30 (11791945) runs import ($SCRATCH/tmp/l5_t69/snap, READ ONLY).  It answers two things the record lists as NOT SHOWN (logs/l5_twoway/t77/README.md section 1): run-to-run repeatability in the read window (T74 term (e) rests on one start-up pair) and the ASSUMPTION of T69 README 1.2 that run 11790528 (snap60) and the T69 snapshot (HEAD 1d906bfa) give the same loads.  N20 here is a REPEAT of run 11790528, not a new mesh: it is a repeat measurement, never a convergence point.
# The case is that of run 11790528 with NO difference (chord_divisions 20, same generator, same keys): WF=false SV=true KGU=false CONVLIM=1e-6 CONE=true PRESWEEP=true, twist estimator ring (no TWEST), follower load direction off (no FOLLOW), web_min_thickness 0.001, tip cap default, MAXT 60.  The generator is scripts/slurm/l5_t64_tight.sbatch, executed from its FROZEN COPY inside the snapshot ($SNAP/scripts/slurm/, byte-identical to HEAD's): L166 / L175 recorded
# that a batch script edited on disk while it runs breaks the job after the simulation (bash reads by byte offset), so nothing the job executes is read from the working tree.
# The code is THE SAME SNAPSHOT as the T69 N30 and T70 N15 runs (COMMIT file, HEAD 1d906bfa, the .so of snap60 md5 8d1ae33ad5c32e2b6310420b5b270fb6).  The job prints the snapshot's COMMIT line, md5s and digest, which are the proof.
# The in-job proof stops the run (exit 4) if the snapshot is not the one imported, the T64 projector or the T66 root-search record is absent, or the estimator / follower keys are not ring / off; it prints the mesher of the fluid and the solid
# (GmshBladeMesh.describe(), the configuration the code builds) and the environment variables that could reach the mesher.  Two case diffs: against run 11790528 (N20), which must be EMPTY (exit 6 otherwise), and against the dry-look case of the N30 run (login1768278), which may differ ONLY in the chord_divisions line of
# fluid.yaml / solid.yaml (30 -> 20; exit 6 otherwise).  DRYONLY=true stops after the proof and the case diffs (login-node look).  Not restart-safe (a requeue starts from t = 0).
# usage (repo root; the parent chooses the partition with fewer of the user's RUNNING jobs, about 4 running per partition; coupled runs take --nodes=1 --ntasks=8, the L145 exception):
#   sbatch --partition=<sequana_cpu|sequana_cpu_bigmem> --nodes=1 --ntasks=8 --time=<hh:mm:ss> --job-name=l5t77_n20 scripts/slurm/l5_t77_run.sbatch
#   DRYONLY on the login node:  DRYONLY=true bash scripts/slurm/l5_t77_run.sbatch
# Output: $SCRATCH/l5_twoway/t77/n20_sv_tight60_t77_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t77/run-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t77/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${DRYONLY:=false}"
: "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID   # one id for this script and the generator it calls (a login-node dry run has no job id)
# SNAP is the T69 snapshot on purpose (same code as the N15 and N30 runs); this job never writes into it or into $SCRATCH/tmp/l5_t69 (no bytecode is written: PYTHONDONTWRITEBYTECODE).
: "${SNAP:=$SCRATCH/tmp/l5_t69/snap}" "${MAXT:=60}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
: "${REF30:=$SCRATCH/l5_twoway/t69/n30_sv_tight60_t69_kgu_false-11791945}"   # the N30 run itself (2026-12-27, T140: the dry-look case named here before was deleted by the clean-up; the N30 run's own case/ is byte-identical to its fluid.yaml, T69 README 6.6)
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in run 11790528 and the T69 N30 run
TIGHT=$SNAP/scripts/slurm/l5_t64_tight.sbatch
export SNAP WF=false MAXT SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight${MAXT}_t77_kgu_false N=20 CONE=true OUT=t77 DRY=false PRESWEEP=true TWEST= FOLLOW=
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t77/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T77 N20 start $(date -Is) snapshot=$SNAP max-time=$MAXT dryonly=$DRYONLY"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
[ -f "$TIGHT" ] || { echo "frozen generator $TIGHT absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5; frozen generator md5: $(md5sum "$TIGHT" | cut -c1-32)"
echo "T77 PROOF snapshot COMMIT line (the T69 N30 run reads the same file): $(head -n 1 "$SNAP/COMMIT" | cut -c1-60); md5 of aeroelast/solvers/bem/fsi_participant.py: $(md5sum "$SNAP/src/aeroelast/solvers/bem/fsi_participant.py" | cut -c1-32); engine.py: $(md5sum "$SNAP/src/aeroelast/solvers/bem/engine.py" | cut -c1-32)"
echo "T77 PROOF snapshot digest (md5 of the md5s of every non-bytecode file under src tools scripts COMMIT; the T77 README section 1.2 records the value read before the run): $(cd "$SNAP" && find src tools scripts COMMIT -type f ! -name '*.pyc' ! -path '*/__pycache__/*' | LC_ALL=C sort | xargs md5sum | md5sum | cut -c1-32)"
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
print("T77 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__)
print("T77 PROOF case bem keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep", "deformed_load_direction", "twist_estimator", "cone_structure", "wall_flow_realisation")},
      "-> estimator", est, "follow", follow, "| T64 projector present", has_t64, "| T66 root-search record present", has_t66)
sizes = {}
for who in ("fluid", "solid"):
    p = yaml.safe_load(open("case/%s.yaml" % who))["mesh"]["generator"]["params"]
    m = gmsh_blade_from_config(p["yaml_file"], p, default_skin="oml")
    sizes[who] = m.chord_divisions
    print("T77 PROOF %s mesher params %s -> %s" % (who, p, m.describe()))
ok = not bad and has_t64 and has_t66 and est == "ring" and not follow and sizes == {"fluid": 20.0, "solid": 20.0} and bem.get("wall_flow_realisation") is False
if not ok:
    print("T77 PROOF FAILED", bad, has_t64, has_t66, est, follow, sizes, bem.get("wall_flow_realisation")); sys.exit(1)
print("T77 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T77 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T77 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
# case diff 1: against run 11790528 (N20): the case must be IDENTICAL (empty diff)
echo "case diff against the reference case (run 11790528, N20); it must be EMPTY:"
diff -r "$REF/case" "$RUN/case" | tee "$RUN/case_diff_vs_t64.txt" | head -n 20
[ ! -s "$RUN/case_diff_vs_t64.txt" ] || { echo "case differs from run 11790528 ($(wc -l < "$RUN/case_diff_vs_t64.txt") diff line(s)): the run is not started"; exit 6; }
echo "case diff OK: EMPTY (the case is identical to that of the N20 run 11790528)"
# case diff 2: against the case of the N30 run (T69 dry-look case): only the chord_divisions 30 -> 20 lines
[ -d "$REF30/case" ] || { echo "N30 reference case $REF30/case absent: the run is not started"; exit 6; }
echo "case diff against the N30 case (T69, $REF30); only the chord_divisions line of fluid.yaml and solid.yaml may differ:"
diff -r "$REF30/case" "$RUN/case" | tee "$RUN/case_diff_vs_t69.txt" | head -n 20
EXTRA30=$(grep '^[<>]' "$RUN/case_diff_vs_t69.txt" | grep -v -E '^[<>] +chord_divisions: (30|20)( |$)' | wc -l)
NCD30=$(grep -c -E '^> +chord_divisions: 20( |$)' "$RUN/case_diff_vs_t69.txt")
[ "$EXTRA30" -eq 0 ] && [ "$NCD30" -eq 2 ] || { echo "case differs from the N30 case in $EXTRA30 line(s) beyond chord_divisions (or chord_divisions 20 lines = $NCD30, expected 2): the run is not started"; exit 6; }
echo "case diff OK: only chord_divisions 30 -> 20 in fluid.yaml and solid.yaml (vs the N30 case of T69)"
if [ "$DRYONLY" = true ]; then echo "DRYONLY=true: stopped before the launch ($RUN)"; exit 0; fi
exec bash "$TIGHT"
