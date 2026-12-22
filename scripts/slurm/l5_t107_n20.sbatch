#!/bin/bash
# L5 T107 (odd/tasks/l5-two-way.md T107, S5 S7 S10; user decision 2026-12-22 "Corregir el proyector y volver a medir D1-D3 (recomendado)", after T103): the 60 s coupled N20 run of run 11790528 (T64, the production
# L5 two-way case) with the COMPLETED follower options on: bem.deformed_load_direction: true (T58, direction of Np) and bem.deformed_moment_axis: true (T107, axis of Mp).  NOT SUBMITTED by the writer.
# Everything else is the run of 11790528 byte for byte: the case is the committed copy cases/l5_twoway_rated/t107_n20/ (fluid.yaml, solid.yaml, precice-config.xml; the files of that run's case/ plus the two key lines of
# fluid.yaml), i.e. WF=false (wall_flow_realisation false), structural velocity on, kg_use_deformed_coords false, coupling limit 1e-6, N20 chord-scaled gmsh mesh, cone_structure true, deformed_presweep true, 60 s.
# MESH it builds (AGENTS Physics discipline 9; printed by the job from the generator's own describe()):
#   GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001
#   in both yamls (params: skin_reference mid, chord_divisions 20, web_min_thickness 0.001, span_aspect 1.0, h_range [0.05, 0.25]); no environment variable reaches the production mesher (core/mesh and cli/run_bem_fsi read no os.environ);
#   the job prints `env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)'` for the record.  Convergence evidence of this mesh is N20-N30 only for the quantities of S6 (odd/tasks/l5-two-way.md L74, L97), one mesh for every D / W row: no mesh-converged claim.
# THE RIGID TWIN: the D1-D3 delta is flexible minus rigid in the SAME definition; the moment axis moves the rigid torque (+0.17 %), so the stored rigid twin of T65 / T68 (keys off) is NOT this run's twin.  The twin is read with
# the case's own two keys (tools/l5tw_t65_nodal.py builds the production participant from the run's case/fluid.yaml with zero displacement): logs/l5_twoway/t107/README.md section 5.
# Code: a FROZEN snapshot (nothing the job executes is read from the working tree: L166 / L175, a batch script edited on disk while it runs breaks the job after the simulation), the T34 .so (md5 below; crates/ unchanged).
# preparation (once, repo root, AFTER the T107 commit; the snapshot must carry the T107 projector and participant, the job proof stops the run with exit 4 otherwise):
#   S=$SCRATCH/tmp/l5_t107/snap; mkdir -p $S && git archive HEAD src/aeroelast tools/l5tw_t5_cases cases/l5_twoway_rated/t107_n20 | tar -x -C $S \
#     && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/*.so $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/__init__.py $S/src/_aeroelast/ \
#     && echo "HEAD $(git rev-parse HEAD)" > $S/COMMIT
# usage (repo root; choose the partition with fewer of YOUR running jobs, sequana_cpu or sequana_cpu_bigmem, about 4 running per partition, AGENTS; --nodes=1 --ntasks=8 is the documented exception, L145 / L166):
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t107_n20 scripts/slurm/l5_t107_n20.sbatch
#   login-node dry run (proof + case diff only, no launch):   DRYONLY=true bash scripts/slurm/l5_t107_n20.sbatch
# Expected wall time 4:20-5:30 h (N20, jobs 11786724, 11790528, T68's three runs).  NOT restart-safe (a requeue starts at t = 0).  Never edit this file while the job is pending or running.
# Output: $SCRATCH/l5_twoway/t107/n20_sv_tight60_t107_follow_axis_kgu_false-<jobid>/ ; SLURM log logs/l5_twoway/t107/run-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t107/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${DRYONLY:=false}" "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID   # a login-node dry run has no job id
: "${SNAP:=$SCRATCH/tmp/l5_t107/snap}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in runs 11790528 and 11791380
CASE_SRC=$SNAP/cases/l5_twoway_rated/t107_n20
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t107/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID} T107 start $(date -Is) snapshot=$SNAP dryonly=$DRYONLY"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5"
for f in fluid.yaml solid.yaml precice-config.xml; do [ -f "$CASE_SRC/$f" ] || { echo "case file $CASE_SRC/$f absent from the snapshot"; exit 2; }; done
[ -d "$REF/case" ] || { echo "reference case $REF/case absent"; exit 2; }
RUN=$SCRATCH/l5_twoway/t107/n20_sv_tight60_t107_follow_axis_kgu_false-${SLURM_JOB_ID}
mkdir -p "$RUN/case" && cp -p "$CASE_SRC"/fluid.yaml "$CASE_SRC"/solid.yaml "$CASE_SRC"/precice-config.xml "$RUN/case/" || { echo "case copy failed"; exit 3; }
grep -c '<max-time value="60" />' "$RUN/case/precice-config.xml" | sed 's/^/precice max-time 60 lines: /'
[ "$(grep -c '<max-time value="60" />' "$RUN/case/precice-config.xml")" = 1 ] || { echo "the case is not the 60 s case"; exit 3; }
( cd "$RUN" && "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" > "$RUN/proof.out" 2>&1 <<'PY'
import inspect, sys, yaml
import aeroelast, _aeroelast
from aeroelast.solvers.bem import fsi_participant as fp, force_projection as fpm
snap = sys.argv[1]
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
bad = [m.__file__ for m in (aeroelast, _aeroelast, fp, fpm) if not m.__file__.startswith(snap)]
has_axis = "moment_axis_follows_load" in inspect.signature(fpm.ForceProjector.project).parameters and hasattr(fp, "follower_moment_axis_enabled")
has_t64 = hasattr(fp.BEMFSIParticipant, "_integration_lengths") and hasattr(fpm, "ccblade_strip_lengths")
direction = fp.follower_load_direction_enabled(bem)  # raises without deformed_precurve
axis = fp.follower_moment_axis_enabled(bem)
est = fp.twist_estimator_mode(bem)
print("T107 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__)
print("T107 PROOF case bem keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep", "deformed_load_direction", "deformed_moment_axis", "twist_estimator")}, "-> direction", direction, "axis", axis, "estimator", est, "T107 projector present", has_axis, "T64 projector present", has_t64)
if bad or not has_axis or not has_t64 or not direction or not axis or est != "ring":
    print("T107 PROOF FAILED", bad, has_axis, has_t64, direction, axis, est); sys.exit(1)
print("T107 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T107 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T107 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "case diff against the reference case (run 11790528, T64); only the two key lines of the follower options may differ:"
diff -r "$REF/case" "$RUN/case" | tee "$RUN/case_diff_vs_t64.txt" | head -n 20
EXTRA=$(grep -v -E '^(diff -r |[0-9,]+[acd][0-9,]+$|---$)' "$RUN/case_diff_vs_t64.txt" | grep -v -E '^> +(deformed_load_direction|deformed_moment_axis): true( |$)' | wc -l)
[ "$EXTRA" -eq 0 ] || { echo "case differs from run 11790528 in $EXTRA line(s) beyond the two key lines: the run is not started"; exit 6; }
echo "case diff OK: only the two key lines (deformed_load_direction, deformed_moment_axis)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
cd "$RUN" || exit 2
"$REPO/scripts/aeroenv.sh" python -c "
import yaml, aeroelast
from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
for who in ('fluid', 'solid'):
    cfg = yaml.safe_load(open('case/%s.yaml' % who))
    p = cfg['mesh']['generator']['params']
    print(who, 'mesher:', gmsh_blade_from_config(p['yaml_file'], p, default_skin='oml').describe())
" 2>&1 | grep -v -i "$FILTER"
if [ "$DRYONLY" = true ]; then echo "DRYONLY=true: stopped before the launch ($RUN)"; exit 0; fi

export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export RUST_LOG=${RUST_LOG:-info}
export PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 >/dev/null 2>&1 || true
echo "snapshot .so md5: $(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32); run=$RUN start $(date -Is)"
# Solid is the preCICE acceptor: start it first, then the BEM connector (same launch as T15 / T64).
"$REPO/scripts/aeroenv.sh" aeroelast case/solid.yaml --workdir "$RUN" > "$RUN/solid.log" 2>&1 &
SOLID_PID=$!
sleep 5
"$REPO/scripts/aeroenv.sh" aeroelast-bem-fsi case/fluid.yaml --workdir "$RUN" > "$RUN/fluid.log" 2>&1 &
FLUID_PID=$!
wait "$FLUID_PID"; FLUID_RC=$?
wait "$SOLID_PID"; SOLID_RC=$?
echo "fluid exit $FLUID_RC, solid exit $SOLID_RC, end $(date -Is)"
grep -c "coupling iter" "$RUN/fluid.log" | sed 's/^/fluid coupling iterations logged: /'
grep -c "bem.deformed_moment_axis on" "$RUN/fluid.log" | sed 's/^/fluid log lines naming the moment-axis option: /'
tail -n 3 "$RUN/solid.log" "$RUN/fluid.log" | cut -c1-300
[ "$FLUID_RC" -eq 0 ] && [ "$SOLID_RC" -eq 0 ]
