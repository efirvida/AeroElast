#!/bin/bash
# T17 copy of scripts/slurm/l5_t15_run.sbatch (odd/tasks/l5-two-way.md T17, L44). Differences, all of them:
#   (1) OUT default t17, --output dir logs/l5_twoway/t17/, TMPDIR job dir l5_t17;
#   (2) the case templates are read from the frozen snapshot ($SNAP/tools/l5tw_t5_cases, byte-identical to the tree's, git diff 0c8ffe34..HEAD empty);
#   (3) web_min_thickness: $WEBMIN (default 0.001 m) is added under mesh.generator.params of BOTH generated yamls (tools/ is not edited: the generated
#       yaml is patched like the T15c TIPCAP switch; GmshBladeMesh forwards it, gmsh_blade.py _GMSH_SIZING_KEYS, L43). WEBMIN=none leaves it out (= T15 case);
#   (4) GATE_ONLY=true: generate the case, build the run meshes through the run path and print describe() + the web-floor report, then stop
#       (logs/l5_twoway/t17/gate_t17.py); RIGID=true adds the rigid twin record (tools/l5tw_t5_rigid.py) on the generated fluid yaml.
# The code under test is the snapshot: `git archive HEAD src` + the installed release _aeroelast .so (with the stepper mass fix ca7ff689),
# logs/l5_twoway/t17/README.md.  Everything else the run builds is identical to T15.
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t17/t17-%x-%j.out
# usage (repo root):
#   SNAP=$SCRATCH/tmp/l5_t17/snap
#   sbatch --partition=<p> --time=<t> --job-name=l5t17_n{20,30} \
#          --export=ALL,SNAP=$SNAP,TAG=n{20,30},N={20,30},WF=false,MAXT=60,OUT=t17,CONE=true scripts/slurm/l5_t17_run.sbatch
# Output: $SCRATCH/l5_twoway/$OUT/<tag>-<jobid>/ (bem_fsi_results/bem_report.csv + <t>/bem_sectional.csv, results/, *.log, case/).
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell   # templates and aeroenv.sh unchanged since T15; the code under test is $SNAP/src
: "${CONE:=true}" "${OUT:=t17}" "${PRECURVE:=true}" "${WEBMIN:=0.001}" "${GATE_ONLY:=false}" "${RIGID:=false}"
: "${SNAP:?set SNAP to the frozen src snapshot}" "${TAG:?set TAG}" "${N:?set N (chord divisions)}" "${WF:?set WF true|false}" "${MAXT:?set MAXT (s)}"
REPO=$PWD
if ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then :; else
  echo "snapshot $SNAP carries no _aeroelast .so (the shim would shadow the venv package or import nothing)"; exit 2
fi
export TMPDIR=$SCRATCH/tmp/l5_t17/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID:-login$$}
mkdir -p "$RUN/case"
for f in fluid solid; do
  sed -e "s|@REPO@|$REPO|g" -e "s|@N@|$N|g" -e "s|@WF@|$WF|g" "$SNAP/tools/l5tw_t5_cases/$f.yaml.in" > "$RUN/case/$f.yaml"
done
if [ "$CONE" = true ]; then
  sed -i 's|^\(  precone: -4.0.*\)$|\1\n  cone_structure: true             # S39: the participant mesh is coned about the hub, as the structure|' "$RUN/case/fluid.yaml"
  printf 'bem:\n  precone: -4.0\n  cone_structure: true\n  hub_radius: 3.97\n' >> "$RUN/case/solid.yaml"
fi
if [ "${TIPCAP:-true}" = false ]; then sed -i 's|^\( *\)chord_divisions: \(.*\)$|\1chord_divisions: \2\n\1tip_cap: false|' "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"; fi
# K_G key of the generated case = KGU (default false: reference coordinates, l5-two-way L84, T29); set in both directions so an old snapshot template cannot decide it
case "${KGU:-false}" in true|false) sed -i "s|kg_use_deformed_coords: [a-z]*|kg_use_deformed_coords: ${KGU:-false}|" "$RUN/case/solid.yaml";; *) echo "KGU must be true or false"; exit 2;; esac
# T17: the web-end thickness floor, in BOTH yamls (the fluid participant and the solid build their own mesh with the same generator block)
if [ "$WEBMIN" != none ]; then sed -i 's|^\( *\)chord_divisions: \(.*\)$|\1chord_divisions: \2\n\1web_min_thickness: '"$WEBMIN"'   # T17 (L43): total-thickness floor of the web elements at the free end [m]|' "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"; fi
grep -n "tip_cap\|kg_use_deformed_coords\|web_min_thickness" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
if [ "$PRECURVE" = false ]; then
  sed -i 's|^\(  deformed_precurve:\) true|\1 false|' "$RUN/case/fluid.yaml"
fi
grep -n "deformed_precurve\|write_vtu" "$RUN/case/fluid.yaml"
grep -n "cone_structure" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
sed -e "s|@MAXT@|$MAXT|g" "$SNAP/tools/l5tw_t5_cases/precice-config.xml.in" > "$RUN/case/precice-config.xml"

export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 RUST_LOG=${RUST_LOG:-info}
export PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 >/dev/null 2>&1 || true
cd "$RUN"
echo "job ${SLURM_JOB_ID:-login} tag=$TAG cone=$CONE N=$N wall_flow=$WF web_min=$WEBMIN max-time=$MAXT gate_only=$GATE_ONLY snapshot=$SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo 'commit file absent')) run=$RUN start $(date -Is)"
echo "snapshot .so md5: $(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
"$REPO/scripts/aeroenv.sh" python -c "
import aeroelast, yaml, _aeroelast
print('aeroelast from', aeroelast.__file__, '| _aeroelast from', _aeroelast.__file__, '| run_newmark_reduced_response:', hasattr(_aeroelast, 'run_newmark_reduced_response'))
from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
for who in ('fluid', 'solid'):
    cfg = yaml.safe_load(open('case/%s.yaml' % who))
    p = cfg['mesh']['generator']['params']
    print(who, 'mesher:', gmsh_blade_from_config(p['yaml_file'], p, default_skin='oml').describe())
    if who == 'fluid':
        print('fluid bem flags:', {k: cfg['bem'][k] for k in ('deformed_twist', 'deformed_radius', 'deformed_precurve', 'cone_structure', 'wall_flow_realisation', 'tilt', 'precone', 'wind_speed', 'shear_exp')})
" 2>&1 | grep -v -i "$FILTER"

if [ "$GATE_ONLY" = true ]; then
  # the gate: the run meshes through the run path (fluid: run_bem_fsi._build_mesh; solid: the same generator block, rcm), and the web-floor report
  G=$REPO/logs/l5_twoway/t17
  mkdir -p "$G/case_N$N" && cp "$RUN"/case/fluid.yaml "$RUN"/case/solid.yaml "$G/case_N$N/"
  "$REPO/scripts/aeroenv.sh" python -u "$G/gate_t17.py" case/fluid.yaml case/solid.yaml 2>&1 | grep -v -i "$FILTER"
  if [ "$RIGID" = true ]; then
    "$REPO/scripts/aeroenv.sh" python -u "$REPO/tools/l5tw_t5_rigid.py" case/fluid.yaml "$G/rigid_cone_N${N}_t17.json" 2>&1 | grep -v -i "$FILTER" | tail -n 5
  fi
  echo "gate end $(date -Is)"
  exit 0
fi

# Solid is the preCICE acceptor: start it first, then the BEM connector (same launch as T15).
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
