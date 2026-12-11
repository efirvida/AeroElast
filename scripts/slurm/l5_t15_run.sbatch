#!/bin/bash
# T15 copy of scripts/slurm/l5_t5f_run.sbatch (L35): ONLY the main-tree cd, the --output dir logs/l5_twoway/t15/, TMPDIR job dir l5_t15 and OUT default t15 differ; everything the run builds is identical.
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t15/t15-%x-%j.out
# L5 two-way T5f (odd/tasks/l5-two-way.md S5 S6, L29): the T5 two-way rated run (scripts/slurm/l5_t5_run.sbatch, same templates) with the CONED structure
# (bem.cone_structure: true in BOTH yamls, S39 / user L98), the only change; the production two-way run, BEM participant (aeroelast-bem-fsi)
# <-> rotor shell (aeroelast) over preCICE, deformed twist + radius + precurve ON, skin wall-length twist weights (production),
# tilt -6 / precone -4, 10.59 m/s, 7.56 rpm, tower off.  Frozen source snapshot: `git archive <rev> src` (pattern l5_t8_nl.sbatch).
# usage (repo root; mkdir -p logs/l5_twoway/t5f first):
#   SNAP=$SCRATCH/tmp/l5_t5e/snap_fix   # git archive 80ec7c13 src + the 589508f9 K_G revolution-mean fix, release .so (logs/l5_twoway/t5e/README.md)
#   sbatch --partition=<p> --time=<t> --job-name=l5t5_<tag> \
#          --export=ALL,SNAP=$SNAP,TAG=<tag>,N=<chord divisions>,WF=<true|false>,MAXT=<seconds> scripts/slurm/l5_t5_run.sbatch
# CONE=false OUT=t5e: the T5e straight run (no cone_structure) with the K_G fix; write_vtu false comes from tools/l5tw_t5_cases/fluid.yaml.in (L30 output switch).
# Output: $SCRATCH/l5_twoway/$OUT/<tag>-<jobid>/ (bem_fsi_results/bem_report.csv + <t>/bem_sectional.csv, results/, *.log, case/).
# Analysis: scripts/aeroenv.sh python tools/l5tw_t5_report.py ... (settled whole revolutions, flexible minus rigid, verdicts).
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell   # T15: the main tree at HEAD 0c8ffe34 (templates tools/l5tw_t5_cases/ and aeroenv.sh byte-identical to the fem-shell-t5f worktree); the code under test is $SNAP/src
: "${CONE:=true}" "${OUT:=t15}" "${PRECURVE:=true}"   # CONE=false -> straight structure (T5e K_G-fix stability run, OUT=t5e); PRECURVE=false -> T4 twin without the flap/precurve channel (L33)
: "${SNAP:?set SNAP to the frozen src snapshot}" "${TAG:?set TAG}" "${N:?set N (chord divisions)}" "${WF:?set WF true|false}" "${MAXT:?set MAXT (s)}"
REPO=$PWD
if ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then :; elif [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export TMPDIR=$SCRATCH/tmp/l5_t15/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src
RUN=$SCRATCH/l5_twoway/$OUT/${TAG}-${SLURM_JOB_ID:-login$$}
mkdir -p "$RUN/case"
for f in fluid solid; do
  sed -e "s|@REPO@|$REPO|g" -e "s|@N@|$N|g" -e "s|@WF@|$WF|g" "tools/l5tw_t5_cases/$f.yaml.in" > "$RUN/case/$f.yaml"
done
# the coned structure: the fluid yaml gets bem.cone_structure, the solid yaml a bem block with the same precone and the hub radius (core/mesh/cone.py: structure_precone, cone_pivot)
if [ "$CONE" = true ]; then
  sed -i 's|^\(  precone: -4.0.*\)$|\1\n  cone_structure: true             # S39: the participant mesh is coned about the hub, as the structure|' "$RUN/case/fluid.yaml"
  printf 'bem:\n  precone: -4.0\n  cone_structure: true\n  hub_radius: 3.97\n' >> "$RUN/case/solid.yaml"
fi
# T15c pilots (L39): TIPCAP=false -> tip_cap: false in both generator blocks; KGU=true -> kg_use_deformed_coords true (default false, T29)
if [ "${TIPCAP:-true}" = false ]; then sed -i 's|^\( *\)chord_divisions: \(.*\)$|\1chord_divisions: \2\n\1tip_cap: false|' "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"; fi
# K_G key of the generated case = KGU (default false: reference coordinates, l5-two-way L84, T29); set in both directions so an old snapshot template cannot decide it
case "${KGU:-false}" in true|false) sed -i "s|kg_use_deformed_coords: [a-z]*|kg_use_deformed_coords: ${KGU:-false}|" "$RUN/case/solid.yaml";; *) echo "KGU must be true or false"; exit 2;; esac
grep -n "tip_cap\|kg_use_deformed_coords" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
if [ "$PRECURVE" = false ]; then
  sed -i 's|^\(  deformed_precurve:\) true|\1 false|' "$RUN/case/fluid.yaml"
fi
grep -n "deformed_precurve\|write_vtu" "$RUN/case/fluid.yaml"
grep -n "cone_structure" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
sed -e "s|@MAXT@|$MAXT|g" tools/l5tw_t5_cases/precice-config.xml.in > "$RUN/case/precice-config.xml"

export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 RUST_LOG=${RUST_LOG:-info}
export PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 >/dev/null 2>&1 || true
cd "$RUN"
echo "job ${SLURM_JOB_ID:-login} tag=$TAG cone=$CONE N=$N wall_flow=$WF max-time=$MAXT snapshot=$SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo 'commit file absent')) run=$RUN start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
"$REPO/scripts/aeroenv.sh" python -c "
import aeroelast, yaml
print('aeroelast from', aeroelast.__file__)
from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
for who in ('fluid', 'solid'):
    cfg = yaml.safe_load(open('case/%s.yaml' % who))
    p = cfg['mesh']['generator']['params']
    print(who, 'mesher:', gmsh_blade_from_config(p['yaml_file'], p, default_skin='oml').describe())
    if who == 'fluid':
        print('fluid bem flags:', {k: cfg['bem'][k] for k in ('deformed_twist', 'deformed_radius', 'deformed_precurve', 'cone_structure', 'wall_flow_realisation', 'tilt', 'precone', 'wind_speed', 'shear_exp')})
" 2>&1 | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active"

# Solid is the preCICE acceptor: start it first, then the BEM connector (same launch as logs/check/l5_twoway/run-twoway.sh).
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
