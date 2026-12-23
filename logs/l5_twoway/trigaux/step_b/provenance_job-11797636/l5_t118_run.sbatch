#!/bin/bash
# L5 T118 (odd/tasks/l5-two-way.md T118, S20; pre-set logs/l5_twoway/trigaux/STEP_B_PRESET.md, hashed in logs/l5_twoway/trigaux/step_b/preset_sha256.txt): the coupled run of our shell + CCBlade at the Trigaux point
# (U = 9 m/s uniform, 6.45 rpm prescribed, tilt -6 / cone 4 (precone -4, deck sign) / prebend / pitch 0, gravity ON with the tilted vector of tools/l5tw_t117_gravity.py): the L5 PRODUCTION case (the case/ of run 11790528,
# T64) with the lines named in logs/l5_twoway/trigaux/step_b/expected_case_diff_*.txt changed and nothing else (job proof: exit 6 otherwise).
#   CASE=t118_n20  : N20 chord-scaled gmsh mesh, 60 s        CASE=t118_n30 : N30, 60 s        CASE=t118_n20_smoke_ctl : the smoke control (T32's untilted gravity), only with SMOKE=true
#   SMOKE=true MAXT=0.4 : the same script with <max-time> rewritten in the RUN'S copy of precice-config.xml (never in the case files); output under $SCRATCH/l5_twoway/t118/smoke-*; DRYONLY=true : proofs only, no launch
# Code: a FROZEN snapshot (nothing the job executes is read from the working tree: L166 / L175, a batch script edited on disk while it runs breaks the job after the simulation): git archive HEAD src/aeroelast + the
# T34 .so (md5 below; crates/ unchanged) + the untracked tools/cases of this task copied in at preparation (their sha256 are checked against logs/l5_twoway/trigaux/step_b/case_sha256.txt).
# preparation (once, repo root; the recipe is run by the parent / the worker BEFORE the first sbatch and never repeated while a job is pending or running):
#   S=$SCRATCH/tmp/l5_t118/snap; mkdir -p $S && git archive HEAD src/aeroelast | tar -x -C $S && mkdir -p $S/src/_aeroelast $S/tools $S/cases \
#     && cp -p $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/*.so $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/__init__.py $S/src/_aeroelast/ \
#     && cp -p tools/l5tw_t117_gravity.py tools/l5tw_t118_cases.py $S/tools/ && cp -rp cases/l5_twoway_rated/t118_n20 cases/l5_twoway_rated/t118_n30 cases/l5_twoway_rated/t118_n20_smoke_ctl $S/cases/ \
#     && echo "HEAD $(git rev-parse HEAD)" > $S/COMMIT
# usage (repo root; choose the partition with fewer of YOUR running jobs, sequana_cpu or sequana_cpu_bigmem, about 4 running per partition, AGENTS; --nodes=1 --ntasks=8 is the documented exception for coupled runs, L145 / L166):
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t118_n20 --export=ALL,CASE=t118_n20 scripts/slurm/l5_t118_run.sbatch
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t118_n30 --export=ALL,CASE=t118_n30 scripts/slurm/l5_t118_run.sbatch
# Expected wall time: N20 5:15-5:29 h (runs 11790528, 11796547), N30 7:04 h (11791945).  NOT restart-safe: a requeue starts at t = 0 (no checkpoint restart is configured).  Never edit this file while a job is pending or running.
# Output: $SCRATCH/l5_twoway/t118/<case>-<jobid>/ ; SLURM log logs/l5_twoway/trigaux/step_b/run-<name>-<jobid>.out ; provenance logs/l5_twoway/trigaux/step_b/provenance_job-<jobid>/
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/trigaux/step_b/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${DRYONLY:=false}" "${SMOKE:=false}" "${MAXT:=0.4}" "${CASE:?CASE = t118_n20 | t118_n30 | t118_n20_smoke_ctl}" "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID
: "${SNAP:=$SCRATCH/tmp/l5_t118/snap}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
STEPB=$REPO/logs/l5_twoway/trigaux/step_b
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in runs 11790528, 11791380 and 11796547
case "$CASE" in t118_n20|t118_n30) ;; t118_n20_smoke_ctl) [ "$SMOKE" = true ] || { echo "$CASE is a smoke control: SMOKE=true required"; exit 2; } ;; *) echo "unknown CASE $CASE"; exit 2 ;; esac
EXPECTED_DIFF=$STEPB/expected_case_diff_${CASE#t118_}.txt; [ "$CASE" = t118_n20_smoke_ctl ] && EXPECTED_DIFF=$STEPB/expected_case_diff_smoke_ctl.txt; [ "$CASE" = t118_n20 ] && EXPECTED_DIFF=$STEPB/expected_case_diff_n20.txt; [ "$CASE" = t118_n30 ] && EXPECTED_DIFF=$STEPB/expected_case_diff_n30.txt
( cd "$STEPB/.." && sha256sum -c step_b/preset_sha256.txt ) || { echo "Step B pre-set changed or missing: refusing to run"; exit 2; }
CASE_SRC=$SNAP/cases/$CASE
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t118/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID} T118 ($CASE) start $(date -Is) snapshot=$SNAP smoke=$SMOKE maxt=$MAXT dryonly=$DRYONLY partition=${SLURM_JOB_PARTITION:-?} node=$(hostname)"
cat "$SNAP/COMMIT" 2>/dev/null || { echo "snapshot COMMIT file absent"; exit 2; }
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5"
# the case files and tools the job runs are the ones whose hashes were recorded at preparation
( cd "$SNAP" && sha256sum -c "$STEPB/snapshot_sha256.txt" ) || { echo "the snapshot's tools / cases differ from the recorded hashes: the run is not started"; exit 3; }
for f in fluid.yaml solid.yaml precice-config.xml; do [ -f "$CASE_SRC/$f" ] || { echo "case file $CASE_SRC/$f absent from the snapshot"; exit 2; }; done
[ -d "$REF/case" ] || { echo "reference case $REF/case absent"; exit 2; }
if [ "$SMOKE" = true ]; then RUN=$SCRATCH/l5_twoway/t118/smoke-${CASE#t118_}-${SLURM_JOB_ID}; else RUN=$SCRATCH/l5_twoway/t118/${CASE#t118_}-${SLURM_JOB_ID}; fi
[ ! -e "$RUN" ] || { echo "$RUN exists"; exit 2; }
mkdir -p "$RUN/case" && cp -p "$CASE_SRC"/fluid.yaml "$CASE_SRC"/solid.yaml "$CASE_SRC"/precice-config.xml "$RUN/case/" || { echo "case copy failed"; exit 3; }
if [ "$SMOKE" = true ]; then
  sed -i "s|<max-time value=\"60\" />|<max-time value=\"$MAXT\" />|" "$RUN/case/precice-config.xml"
  [ "$(grep -c "<max-time value=\"$MAXT\" />" "$RUN/case/precice-config.xml")" = 1 ] || { echo "smoke max-time edit failed"; exit 3; }
else
  [ "$(grep -c '<max-time value="60" />' "$RUN/case/precice-config.xml")" = 1 ] || { echo "the case is not the 60 s case"; exit 3; }
fi
PROV=$STEPB/provenance_job-${SLURM_JOB_ID}; mkdir -p "$PROV"
{ echo "commit $(git rev-parse HEAD)"; git status --short -- src crates tools/l5tw_t117_gravity.py tools/l5tw_t118_cases.py cases/l5_twoway_rated scripts/slurm/l5_t118_run.sbatch; echo "snapshot $(cat $SNAP/COMMIT)"; echo "snapshot src digest $(find $SNAP/src/aeroelast -name '*.py' | sort | xargs sha256sum | sha256sum | cut -c1-64)"; echo ".so md5 $SO_MD5"; } > "$PROV/git.txt"
cp -p scripts/slurm/l5_t118_run.sbatch "$PROV/"; ( cd "$RUN/case" && sha256sum -- * ) > "$PROV/run_case_sha256.txt"; sha256sum "$STEPB/preset_sha256.txt" >> "$PROV/git.txt"; cat "$STEPB/preset_sha256.txt" >> "$PROV/git.txt"
cat "$PROV/git.txt" "$PROV/run_case_sha256.txt"
( cd "$RUN" && "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" "$CASE" > "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
import numpy as np
import aeroelast, _aeroelast
from aeroelast.solvers.bem import fsi_participant as fp
snap, case = sys.argv[1], sys.argv[2]
sys.path.insert(0, snap + "/tools")
import l5tw_t117_gravity as G
bad = [m.__file__ for m in (aeroelast, _aeroelast, fp, G) if not m.__file__.startswith(snap)]
bem = yaml.safe_load(open("case/fluid.yaml"))["bem"]
sol = yaml.safe_load(open("case/solid.yaml"))
rot = sol["solver"]["rotor"]
g = np.array(rot["gravity"], dtype=float)
ctl = case.endswith("smoke_ctl")
want = G.tilted_gravity(0.0 if ctl else float(bem["tilt"]), rot["rotation_axis"], [0.0, 0.0, 1.0])
direction = fp.follower_load_direction_enabled(bem)
axis = fp.follower_moment_axis_enabled(bem)
est = fp.twist_estimator_mode(bem)
omega_rpm = float(rot["omega"]) * 30.0 / np.pi
ok = (not bad and g.tobytes() == want.tobytes() and not direction and not axis and est == "ring" and abs(omega_rpm - 6.45) < 1e-12 and float(bem["wind_speed"]) == 9.0
      and float(bem["omega"]["initial"]) == float(rot["omega"]) and float(bem["tilt"]) == -6.0 and float(bem["precone"]) == -4.0 and bool(bem["cone_structure"]) and float(bem["pitch"]) == 0.0
      and all(bool(bem[k]) for k in ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep")) and float(sol["performance"]["flow_velocity"]) == 9.0)
print("T118 PROOF imports", aeroelast.__file__, _aeroelast.__file__, fp.__file__, G.__file__)
print("T118 PROOF rpm %.9f wind %s tilt %s precone %s pitch %s cone_structure %s hub_radius %s" % (omega_rpm, bem["wind_speed"], bem["tilt"], bem["precone"], bem["pitch"], bem["cone_structure"], bem.get("hub_radius")))
print("T118 PROOF gravity %s |g| %.15f shaft(+Y) component %.15f in-plane %.15f == tilted_gravity(%s deg) bitwise: %s" % (list(map(float, g)), np.linalg.norm(g), g[1], -g[2], 0.0 if ctl else bem["tilt"], g.tobytes() == want.tobytes()))
print("T118 PROOF keys:", {k: bem.get(k) for k in ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep", "deformed_load_direction", "deformed_moment_axis", "twist_estimator", "wall_flow_realisation")}, "-> follower direction", direction, "axis", axis, "estimator", est)
if not ok:
    print("T118 PROOF FAILED", bad); sys.exit(1)
print("T118 PROOF OK")
PY
)
PROOF_RC=$?
grep 'T118 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T118 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "case diff against the production case (run 11790528's case/): only the lines of $EXPECTED_DIFF may differ"
( cd "$RUN" && PYTHONPATH=$SNAP/tools "$REPO/scripts/aeroenv.sh" python - "$REF/case" "$RUN/case" "$EXPECTED_DIFF" "$SMOKE" <<'PY'
import sys
from pathlib import Path
import l5tw_t118_cases as C
ref, case, exp, smoke = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4] == "true"
want = exp.read_text()
ok = C.expected_diff(ref, case, ("fluid.yaml", "solid.yaml")) == want  # the two yamls differ from the production case by exactly the recorded lines
a, b = (ref / "precice-config.xml").read_text().splitlines(), (case / "precice-config.xml").read_text().splitlines()
extra = [(x, y) for x, y in zip(a, b, strict=True) if x != y] if len(a) == len(b) else None
if smoke:  # the smoke run's own precice-config.xml carries its <max-time>: the only difference allowed there
    ok = ok and extra is not None and all("max-time" in x and "max-time" in y for x, y in extra)
else:
    ok = ok and extra == []
print("yaml diff equals the recorded diff and precice-config.xml %s: %s" % ("differs only in max-time (smoke)" if smoke else "is the production file", ok))
sys.exit(0 if ok else 6)
PY
) | tee "$RUN/case_diff_check.txt"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "the case differs from the production case beyond the expected lines: the run is not started"; exit 6; }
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
# Solid is the preCICE acceptor: start it first, then the BEM connector (same launch as T15 / T64 / T107).
"$REPO/scripts/aeroenv.sh" aeroelast case/solid.yaml --workdir "$RUN" > "$RUN/solid.log" 2>&1 &
SOLID_PID=$!
sleep 5
"$REPO/scripts/aeroenv.sh" aeroelast-bem-fsi case/fluid.yaml --workdir "$RUN" > "$RUN/fluid.log" 2>&1 &
FLUID_PID=$!
wait "$FLUID_PID"; FLUID_RC=$?
wait "$SOLID_PID"; SOLID_RC=$?
echo "fluid exit $FLUID_RC, solid exit $SOLID_RC, end $(date -Is)"
grep -c "coupling iter" "$RUN/fluid.log" | sed 's/^/fluid coupling iterations logged: /'
tail -n 3 "$RUN/solid.log" "$RUN/fluid.log" | cut -c1-300
[ "$FLUID_RC" -eq 0 ] && [ "$SOLID_RC" -eq 0 ]
