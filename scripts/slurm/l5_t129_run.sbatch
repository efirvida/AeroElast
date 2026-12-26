#!/bin/bash
# L5 T129 (odd/tasks/l5-two-way.md T129, L285; pre-set logs/l5_twoway/t129/README.md, hashed in the line labelled rev1 of logs/l5_twoway/t129/preset_sha256.txt): the coupled 60 s follower runs
# (bem.deformed_load_direction + bem.deformed_moment_axis, T107's complete option) of the T129 cut cases, on the corrected mesher, flat_cut read, N20 and N30.  Derived from scripts/slurm/l5_t129_run.sbatch.
#   CASE = fol_n20 | fol_n30 (cases/l5_twoway_rated/t129_<CASE> = t126_cut_n<N> + the two follower lines)
#   SMOKE=true MAXT=0.4 : <max-time> rewritten in the RUN'S copy of precice-config.xml only; output $SCRATCH/l5_twoway/t129/smoke-<case>-<jobid>.   DRYONLY=true : every check, no launch; output dry-<case>-<id>.
# Code: a FROZEN snapshot SNAP (the job imports nothing from the working tree): src/aeroelast of commit 137b3dff (the code of the T129 production runs) + the T34 .so + this task's tool and cases of the commit that
# carries them.  SNAP/COMMIT has two lines: "HEAD <commit of src/aeroelast>" and "CASES <commit of the tool and the cases>"; the job checks each part against its own commit where the node has git.
# preparation (once, repo root, by the parent AFTER the commit; never repeated while a job is pending or running): see logs/l5_twoway/t129/snapshot_prepare.txt
# usage (repo root; the partition with fewer of YOUR running jobs; --nodes=1 --ntasks=8 is the documented exception for coupled runs, L145):
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t129_fol_n20 --export=ALL,CASE=fol_n20 scripts/slurm/l5_t129_run.sbatch
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t129_fol_n30 --export=ALL,CASE=fol_n30 scripts/slurm/l5_t129_run.sbatch
# Expected wall time: N20 5:15-5:29 h, N30 7-10 h.  NOT restart-safe (a requeue starts at t = 0).  Never edit this file while a job is pending or running (bash reads it by offset, L166).
# Exit codes: 2 set-up or snapshot, 3 case copy, 4 in-job proof, 6 case diff, 7 the estimator line of fluid.log is not the case's, 1 a participant failed.
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --no-requeue
#SBATCH --output=logs/l5_twoway/t129/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${DRYONLY:=false}" "${SMOKE:=false}" "${MAXT:=0.4}" "${CASE:?CASE = fol_n20 | fol_n30}" "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID
: "${SNAP:=$SCRATCH/tmp/l5_t129/snap}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
LOGS=$REPO/logs/l5_twoway/t129
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in runs 11790528, 11791945, 11796547
case "$CASE" in fol_n20|fol_n30) EST=flat_cut ;; *) echo "unknown CASE $CASE"; exit 2 ;; esac
N=${CASE##*_n}
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t129/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID} T129 ($CASE, estimator $EST, N$N) start $(date -Is) snapshot=$SNAP smoke=$SMOKE maxt=$MAXT dryonly=$DRYONLY partition=${SLURM_JOB_PARTITION:-?} node=$(hostname)"

# 1) pre-set and snapshot
PRESET=$(awk '$2=="README.md" && $3=="rev1" {print $1}' "$LOGS/preset_sha256.txt" 2>/dev/null)
[ -n "$PRESET" ] || { echo "no rev1 pre-set hash in preset_sha256.txt: refusing to run"; exit 2; }
[ "$(sha256sum < "$LOGS/README.md" | cut -c1-64)" = "$PRESET" ] || { echo "README.md is not the hashed rev1 pre-set: refusing to run"; exit 2; }
echo "pre-set README.md rev1 OK: $PRESET"
[ -s "$SNAP/COMMIT" ] || { echo "snapshot COMMIT file absent: $SNAP/COMMIT"; exit 2; }
echo "snapshot COMMIT: $(cat "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "the snapshot's files differ from its SHA256 list (or the list is absent)"; exit 2; }
echo "snapshot files equal its SHA256 list ($(wc -l < "$SNAP/SHA256") files)"
COMMIT=$(awk 'NR==1 && $1=="HEAD" {print $2}' "$SNAP/COMMIT"); CCOMMIT=$(awk 'NR==2 && $1=="CASES" {print $2}' "$SNAP/COMMIT")
[ -z "$COMMIT" ] || [ -n "$CCOMMIT" ] || { echo "snapshot COMMIT has no CASES line"; exit 2; }
if [ -n "$COMMIT" ] && ! command -v git >/dev/null 2>&1; then echo "no git on $(hostname): equality with commit $COMMIT not re-checked here (SHA256 list checked)"
elif [ -n "$COMMIT" ]; then
  git cat-file -e "${COMMIT}^{commit}" && git cat-file -e "${CCOMMIT}^{commit}" || { echo "COMMIT $COMMIT or $CCOMMIT is not a commit of this repository"; exit 2; }
  mkdir -p "$TMPDIR/commit" && git archive "$COMMIT" src/aeroelast | tar -x -C "$TMPDIR/commit" || { echo "git archive $COMMIT failed"; exit 2; }
  git archive "$CCOMMIT" tools/l5tw_t129_cases.py cases/l5_twoway_rated/t129_"$CASE" | tar -x -C "$TMPDIR/commit" || { echo "git archive $CCOMMIT failed"; exit 2; }
  for p in src/aeroelast tools/l5tw_t129_cases.py cases/l5_twoway_rated/t129_"$CASE"; do
    diff -rq -x __pycache__ "$TMPDIR/commit/$p" "$SNAP/$p" || { echo "snapshot $p differs from its commit ($COMMIT src, $CCOMMIT tool and case)"; exit 2; }
  done
  echo "snapshot src/aeroelast equals commit $COMMIT; tool and case equal commit $CCOMMIT"
elif [ "$DRYONLY" = true ]; then echo "snapshot is not of a commit: accepted for DRYONLY only"
else echo "snapshot COMMIT names no commit ('HEAD <hash>' expected): refusing to run"; exit 2; fi
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5"

# 2) the run's own case copy
CASE_SRC=$SNAP/cases/l5_twoway_rated/t129_$CASE
for f in fluid.yaml solid.yaml precice-config.xml; do [ -f "$CASE_SRC/$f" ] || { echo "case file $CASE_SRC/$f absent from the snapshot"; exit 2; }; done
[ -d "$REF/case" ] || { echo "reference case $REF/case absent"; exit 2; }
PRE=""; [ "$SMOKE" = true ] && PRE=smoke-; [ "$DRYONLY" = true ] && PRE=dry-$PRE
RUN=$SCRATCH/l5_twoway/t129/${PRE}${CASE}-${SLURM_JOB_ID}
[ ! -e "$RUN" ] || { echo "$RUN exists"; exit 2; }
mkdir -p "$RUN/case" && cp -p "$CASE_SRC"/fluid.yaml "$CASE_SRC"/solid.yaml "$CASE_SRC"/precice-config.xml "$RUN/case/" || { echo "case copy failed"; exit 3; }
SMOKE_ARGS=()
if [ "$SMOKE" = true ]; then
  sed -i "s|<max-time value=\"60\" />|<max-time value=\"$MAXT\" />|" "$RUN/case/precice-config.xml"
  SMOKE_ARGS=(--maxt "$MAXT")
else
  [ "$(grep -c '<max-time value="60" />' "$RUN/case/precice-config.xml")" = 1 ] || { echo "the case is not the 60 s case"; exit 3; }
fi
echo "case diff against the production case (run 11790528's case/): exactly the lines of expected_case_diff_$CASE.txt may differ"
"$REPO/scripts/aeroenv.sh" python -I "$SNAP/tools/l5tw_t129_cases.py" check --ref "$REF/case" --case "$RUN/case" --expected "$LOGS/expected_case_diff_$CASE.txt" "${SMOKE_ARGS[@]}" 2>&1 | tee "$RUN/case_diff_check.txt"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "the case differs from the production case beyond the expected lines: the run is not started"; exit 6; }

# 3) in-job proof: imports, keys, mesher
( cd "$RUN" && "$REPO/scripts/aeroenv.sh" python -u - "$SNAP" "$EST" "$N" > "$RUN/proof.out" 2>&1 <<'PY'
import sys, yaml
import aeroelast, _aeroelast
from aeroelast.core.mesh import gmsh_blade
from aeroelast.models.blade.numad.mesh_gen import gmsh_skin
from aeroelast.solvers.bem import fsi_participant as fp, section_contour as sc
snap, est, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
mods = (aeroelast, _aeroelast, fp, sc, gmsh_blade, gmsh_skin)
bad = [m.__file__ for m in mods if not m.__file__.startswith(snap + "/src/")]
print("T129 PROOF imports", *(m.__file__ for m in mods))
cfg = {who: yaml.safe_load(open("case/%s.yaml" % who)) for who in ("fluid", "solid")}
bem, rot = cfg["fluid"]["bem"], cfg["solid"]["solver"]["rotor"]
keys = ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep", "deformed_load_direction", "deformed_moment_axis", "twist_estimator", "wall_flow_realisation", "cone_structure", "tilt", "precone", "wind_speed")
print("T129 PROOF keys:", {k: bem.get(k) for k in keys}, "omega", rot["omega"], "kg_use_deformed_coords", rot["kg_use_deformed_coords"])
mode, direction, axis = fp.twist_estimator_mode(bem), fp.follower_load_direction_enabled(bem), fp.follower_moment_axis_enabled(bem)
print("T129 PROOF estimator", mode, "(expected %s)" % est, "follower direction", direction, "axis", axis)
same_n = True
for who in ("fluid", "solid"):
    p = cfg[who]["mesh"]["generator"]["params"]
    print("T129 PROOF", who, "mesher:", gmsh_blade.gmsh_blade_from_config(p["yaml_file"], p, default_skin="oml").describe())
    same_n = same_n and p["chord_divisions"] == n
ok = not bad and mode == est and direction and axis and same_n
print("T129 PROOF OK" if ok else "T129 PROOF FAILED %s" % bad)
sys.exit(0 if ok else 1)
PY
)
PROOF_RC=$?
grep 'T129 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T129 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
PROV=$LOGS/provenance_${PRE}${CASE}-${SLURM_JOB_ID}; mkdir -p "$PROV"
{ echo "snapshot $(cat "$SNAP/COMMIT")"; echo "snapshot src digest $(cd "$SNAP" && find src/aeroelast -name '*.py' | sort | xargs sha256sum | sha256sum | cut -c1-64)"; echo ".so md5 $SO_MD5"; echo "script $(sha256sum < "$0" | cut -c1-64)"; cat "$LOGS/preset_sha256.txt" 2>/dev/null; ( cd "$RUN/case" && sha256sum -- * ); } | tee "$PROV/provenance.txt"
if [ "$DRYONLY" = true ]; then echo "DRYONLY=true: stopped before the launch ($RUN)"; exit 0; fi

# 4) the run
cd "$RUN" || exit 2
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export RUST_LOG=${RUST_LOG:-info}
export PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 >/dev/null 2>&1 || true
echo "run=$RUN start $(date -Is)"
# Solid is the preCICE acceptor: start it first, then the BEM connector (same launch as T64 / T107 / T118).
"$REPO/scripts/aeroenv.sh" aeroelast case/solid.yaml --workdir "$RUN" > "$RUN/solid.log" 2>&1 &
SOLID_PID=$!
sleep 5
"$REPO/scripts/aeroenv.sh" aeroelast-bem-fsi case/fluid.yaml --workdir "$RUN" > "$RUN/fluid.log" 2>&1 &
FLUID_PID=$!
# echo the estimator lines as soon as the participant is built (at most 1 h), so the SLURM log has them while the run is going
( for _ in $(seq 360); do
    kill -0 "$FLUID_PID" 2>/dev/null || break
    grep -q "BEM twist weights\|BEM twist estimator" "$RUN/fluid.log" && { sleep 20; break; }
    sleep 10
  done
  echo "estimator lines of fluid.log at $(date -Is):"; grep "BEM twist weights\|BEM twist estimator" "$RUN/fluid.log" | head -n 5 | cut -c1-600 ) &
wait "$FLUID_PID"; FLUID_RC=$?
wait "$SOLID_PID"; SOLID_RC=$?
echo "fluid exit $FLUID_RC, solid exit $SOLID_RC, end $(date -Is)"
grep -c "coupling iter" "$RUN/fluid.log" | sed 's/^/fluid coupling iterations logged: /'
RF=$RUN/bem_fsi_results/bem_root_failures.csv; if [ -f "$RF" ]; then echo "bem_root_failures.csv: $(($(wc -l < "$RF") - 1)) rows after the header"; else echo "bem_root_failures.csv ABSENT: root-search failures unknown, not zero"; fi
tail -n 3 "$RUN/solid.log" "$RUN/fluid.log" | cut -c1-300
echo "estimator lines of fluid.log:"; grep "BEM twist estimator" "$RUN/fluid.log" | head -n 5 | cut -c1-600
N_CUT=$(grep -c "BEM twist estimator flat_cut: [0-9]* of [0-9]* strips" "$RUN/fluid.log")
[ "$FLUID_RC" -eq 0 ] && [ "$SOLID_RC" -eq 0 ] || exit 1
if { [ "$EST" = flat_cut ] && [ "$N_CUT" -lt 1 ]; } || { [ "$EST" = ring ] && [ "$N_CUT" -ne 0 ]; }; then echo "the flat_cut line count of fluid.log ($N_CUT) is not that of the estimator $EST: the run is not read"; exit 7; fi
echo "T129 $CASE COMPLETE"
