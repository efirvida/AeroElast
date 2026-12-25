#!/bin/bash
# L5 T126 (odd/tasks/l5-two-way.md T126, L275; pre-set logs/l5_twoway/t126/README.md, revision 1, hashed in the line labelled rev1 of logs/l5_twoway/t126/preset_sha256.txt): the coupled 60 s runs of the L5 production case (the case/ of run 11790528, T64)
# on the corrected mesher (f7f18809), with the production ring twist read and with the opt-in flat cut (bem.twist_estimator: flat_cut), N20 and N30.
#   CASE = ring_n20 (the production case, byte for byte) | ring_n30 (chord_divisions 30) | cut_n20 | cut_n30 (+ the one line twist_estimator: flat_cut)
#   SMOKE=true MAXT=0.4 : <max-time> rewritten in the RUN'S copy of precice-config.xml only; output $SCRATCH/l5_twoway/t126/smoke-<case>-<jobid>.   DRYONLY=true : every check, no launch; output dry-<case>-<id>.
# Code: a FROZEN snapshot SNAP (the job imports nothing from the working tree): src/aeroelast of the commit + the T34 .so (md5 below; crates/ has no commit and no difference between its build commit fdf6a682 and HEAD) +
# this task's tool and cases.  The job refuses a snapshot without a COMMIT file, one whose files differ from its own SHA256 list, (not in DRYONLY) one whose COMMIT does not name a commit, and, where the node has git
# (some compute nodes have none, L133), one whose src/aeroelast, tool or case differ from that commit.
# preparation (once, repo root, by the parent AFTER the commit; never repeated while a job is pending or running):
#   S=$SCRATCH/tmp/l5_t126/snap; test ! -e $S && mkdir -p $S && git archive HEAD src/aeroelast tools/l5tw_t126_cases.py cases/l5_twoway_rated/t126_ring_n20 cases/l5_twoway_rated/t126_ring_n30 cases/l5_twoway_rated/t126_cut_n20 cases/l5_twoway_rated/t126_cut_n30 | tar -x -C $S \
#     && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/*.so $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/__init__.py $S/src/_aeroelast/ && (cd $S && find src tools cases -type f | sort | xargs sha256sum > SHA256) && echo "HEAD $(git rev-parse HEAD)" > $S/COMMIT
# usage (repo root; the partition with fewer of YOUR running jobs, sequana_cpu or sequana_cpu_bigmem; --nodes=1 --ntasks=8 is the documented exception for coupled runs, L145):
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=12:00:00 --job-name=l5t126_ring_n20 --export=ALL,CASE=ring_n20 scripts/slurm/l5_t126_run.sbatch       (cut_n20 likewise)
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=14:00:00 --job-name=l5t126_ring_n30 --export=ALL,CASE=ring_n30 scripts/slurm/l5_t126_run.sbatch       (cut_n30 likewise)
# Expected wall time: N20 5:15-5:29 h, N30 7-8 h.  NOT restart-safe (a requeue starts at t = 0).  Never edit this file while a job is pending or running (bash reads it by offset, L166).
# Exit codes: 2 set-up or snapshot, 3 case copy, 4 in-job proof, 6 case diff, 7 the estimator line of fluid.log is not the case's, 1 a participant failed.
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --no-requeue
#SBATCH --output=logs/l5_twoway/t126/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${DRYONLY:=false}" "${SMOKE:=false}" "${MAXT:=0.4}" "${CASE:?CASE = ring_n20 | ring_n30 | cut_n20 | cut_n30}" "${SLURM_JOB_ID:=login$$}"; export SLURM_JOB_ID
: "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${REF:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
LOGS=$REPO/logs/l5_twoway/t126
SO_MD5_EXPECTED=8d1ae33ad5c32e2b6310420b5b270fb6   # the T34 .so, as in runs 11790528, 11791945, 11796547
case "$CASE" in ring_n20|ring_n30) EST=ring ;; cut_n20|cut_n30) EST=flat_cut ;; *) echo "unknown CASE $CASE"; exit 2 ;; esac
N=${CASE##*_n}
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t126/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID} T126 ($CASE, estimator $EST, N$N) start $(date -Is) snapshot=$SNAP smoke=$SMOKE maxt=$MAXT dryonly=$DRYONLY partition=${SLURM_JOB_PARTITION:-?} node=$(hostname)"

# 1) pre-set and snapshot
PRESET=$(awk '$2=="README.md" && $3=="rev1" {print $1}' "$LOGS/preset_sha256.txt" 2>/dev/null)
[ -n "$PRESET" ] || { echo "no rev1 pre-set hash in preset_sha256.txt: refusing to run"; exit 2; }
[ "$(sha256sum < "$LOGS/README.md" | cut -c1-64)" = "$PRESET" ] || { echo "README.md is not the hashed rev1 pre-set: refusing to run"; exit 2; }
echo "pre-set README.md rev1 OK: $PRESET"
[ -s "$SNAP/COMMIT" ] || { echo "snapshot COMMIT file absent: $SNAP/COMMIT"; exit 2; }
echo "snapshot COMMIT: $(cat "$SNAP/COMMIT")"
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "the snapshot's files differ from its SHA256 list (or the list is absent)"; exit 2; }
echo "snapshot files equal its SHA256 list ($(wc -l < "$SNAP/SHA256") files)"
COMMIT=$(awk 'NR==1 && $1=="HEAD" {print $2}' "$SNAP/COMMIT")
if [ -n "$COMMIT" ] && ! command -v git >/dev/null 2>&1; then echo "no git on $(hostname): equality with commit $COMMIT not re-checked here (SHA256 list checked)"
elif [ -n "$COMMIT" ]; then
  git cat-file -e "${COMMIT}^{commit}" || { echo "COMMIT $COMMIT is not a commit of this repository"; exit 2; }
  mkdir -p "$TMPDIR/commit" && git archive "$COMMIT" src/aeroelast tools/l5tw_t126_cases.py cases/l5_twoway_rated/t126_"$CASE" | tar -x -C "$TMPDIR/commit" || { echo "git archive $COMMIT failed"; exit 2; }
  for p in src/aeroelast tools/l5tw_t126_cases.py cases/l5_twoway_rated/t126_"$CASE"; do
    diff -rq -x __pycache__ "$TMPDIR/commit/$p" "$SNAP/$p" || { echo "snapshot $p differs from commit $COMMIT"; exit 2; }
  done
  echo "snapshot src/aeroelast, tool and case equal commit $COMMIT"
elif [ "$DRYONLY" = true ]; then echo "snapshot is not of a commit: accepted for DRYONLY only"
else echo "snapshot COMMIT names no commit ('HEAD <hash>' expected): refusing to run"; exit 2; fi
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 2; }
echo "snapshot .so md5 (T34): $SO_MD5"

# 2) the run's own case copy
CASE_SRC=$SNAP/cases/l5_twoway_rated/t126_$CASE
for f in fluid.yaml solid.yaml precice-config.xml; do [ -f "$CASE_SRC/$f" ] || { echo "case file $CASE_SRC/$f absent from the snapshot"; exit 2; }; done
[ -d "$REF/case" ] || { echo "reference case $REF/case absent"; exit 2; }
PRE=""; [ "$SMOKE" = true ] && PRE=smoke-; [ "$DRYONLY" = true ] && PRE=dry-$PRE
RUN=$SCRATCH/l5_twoway/t126/${PRE}${CASE}-${SLURM_JOB_ID}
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
"$REPO/scripts/aeroenv.sh" python -I "$SNAP/tools/l5tw_t126_cases.py" check --ref "$REF/case" --case "$RUN/case" --expected "$LOGS/expected_case_diff_$CASE.txt" "${SMOKE_ARGS[@]}" 2>&1 | tee "$RUN/case_diff_check.txt"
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
print("T126 PROOF imports", *(m.__file__ for m in mods))
cfg = {who: yaml.safe_load(open("case/%s.yaml" % who)) for who in ("fluid", "solid")}
bem, rot = cfg["fluid"]["bem"], cfg["solid"]["solver"]["rotor"]
keys = ("deformed_twist", "deformed_radius", "deformed_precurve", "deformed_presweep", "deformed_load_direction", "deformed_moment_axis", "twist_estimator", "wall_flow_realisation", "cone_structure", "tilt", "precone", "wind_speed")
print("T126 PROOF keys:", {k: bem.get(k) for k in keys}, "omega", rot["omega"], "kg_use_deformed_coords", rot["kg_use_deformed_coords"])
mode, direction, axis = fp.twist_estimator_mode(bem), fp.follower_load_direction_enabled(bem), fp.follower_moment_axis_enabled(bem)
print("T126 PROOF estimator", mode, "(expected %s)" % est, "follower direction", direction, "axis", axis)
same_n = True
for who in ("fluid", "solid"):
    p = cfg[who]["mesh"]["generator"]["params"]
    print("T126 PROOF", who, "mesher:", gmsh_blade.gmsh_blade_from_config(p["yaml_file"], p, default_skin="oml").describe())
    same_n = same_n and p["chord_divisions"] == n
ok = not bad and mode == est and not direction and not axis and same_n
print("T126 PROOF OK" if ok else "T126 PROOF FAILED %s" % bad)
sys.exit(0 if ok else 1)
PY
)
PROOF_RC=$?
grep 'T126 PROOF\|Error\|Traceback' "$RUN/proof.out" | grep -v -i "$FILTER"
[ "$PROOF_RC" -eq 0 ] || { echo "T126 PROOF failed (rc $PROOF_RC): the run is not started"; exit 4; }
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
echo "T126 $CASE COMPLETE"
