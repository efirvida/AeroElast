#!/bin/bash
# T71 (odd/tasks/l5-two-way.md T71, S5 S11 S15): copy of scripts/slurm/l5_t64_tight.sbatch (byte-identical to the frozen copy in the T69 snapshot) with ADDITIONS ONLY, taken verbatim from scripts/slurm/l5_t26_run.sbatch (the generator of T26 / T32):
# the ZHOU00 knob (usage line + block) and the GRAVITY knob (block).  Unset, both do nothing and the generated case is byte-identical to that of l5_t64_tight.sbatch (proved by scripts/slurm/l5_t71_run.sbatch: `diff` of the two files has no '<' line).
# T20 copy of scripts/slurm/l5_t19_run.sbatch (odd/tasks/l5-two-way.md T20, S9, L48/L52/L53): structural velocity channel, hypothesis (b) of the 0.79 Hz growth.
# Everything of T19 is kept (the T19 options below still apply); the one addition is SV=true|false (default true since L62: the templates carry the exchange and the keys default on).
#   SV=false      GENERATED case only (templates under tools/ untouched): fluid.yaml bem.structural_velocity: false (after deformed_twist); solid.yaml solver.rotor.send_velocity_to_precice: false
#                 (after send_omega_to_precice); the six Velocity lines of precice-config.xml are removed.  Needs a snapshot taken after L62 (older templates have no Velocity and the SV=true checks stop the job).
#                 Convergence measures and the IQN-ILS data list are NOT touched. Every insertion is checked in the generated files (exit 3 otherwise).
#   PRESWEEP=true|false  fluid.yaml gets bem.deformed_presweep: <value> on the line after bem.deformed_precurve (edge channel of T50 / T51, src/aeroelast/solvers/bem/fsi_participant.py;
#                 the key defaults to true since the user decision of 2026-12-15).  Unset (default) = the key is NOT written: the case inherits the default of the $SNAP it runs on (true from that decision on,
#                 false in a snapshot of 4e8b57f4 or older) and is byte-identical to the T46 case.  true needs a snapshot that carries the key; false is how T46 is reproduced on a post-decision snapshot (ONEWAY=true sets it).
#   FOLLOW=true|false  fluid.yaml gets bem.deformed_load_direction: true on the line after bem.deformed_precurve (T58, S5 S11: the strip load normal follows the deformed flap-plane axis the BEM is given,
#                 src/aeroelast/solvers/bem/fsi_participant.py `_compute_deformed_load_cone`; the participant refuses it without deformed_precurve).  Unset or false (default) = NOTHING is written: the generated case
#                 files are byte-identical to those of the same variables without FOLLOW (T51 / T46 recipe).  true needs a $SNAP that carries the key and PRECURVE true (ONEWAY=true is refused with it).
#   TWEST=box_skin  fluid.yaml gets bem.twist_estimator: box_skin on the line after bem.deformed_twist (T61, S5 S11: the section rotation that feeds the BEM twist is read on the skin between the outer
#                 shear-web junctions, src/aeroelast/solvers/bem/fsi_participant.py `_init_twist_estimator`; NOT the T53 `box`, the web nodes are not coupled).  Unset (default) = NOTHING is written:
#                 the generated case files are byte-identical to those of the same variables without TWEST (T51 / T46 recipe).  box_skin needs a $SNAP that carries the key and TWIST true (ONEWAY=true is refused).
#   DRY=true      generate the case, print the case diffs and exit 0 before anything is launched (login-node check).
#   ZHOU00=true   fluid.yaml bem.tilt -6 -> 0 and bem.precone -4 -> 0 (Zhou et al. 2025 configuration, L76); requires CONE=false
#   GRAVITY=true|false  solid.yaml solver.rotor.gravity [0, 0, 0] -> [0, 0, -9.81] and the words 'gravity off,' of line 2 -> 'gravity ON (T32),' (T32, S15; default false = nothing written)
# Below: the T19 header, unchanged apart from the paths.
# Same frozen snapshot, same case templates, same web_min_thickness 0.001; each run changes ONE existing yaml key of the generated case (patched here, tools/ and src/ untouched):
#   TWIST=false   fluid.yaml bem.deformed_twist   true -> false   (tools/l5tw_t5_cases/fluid.yaml.in:43; read at fsi_participant.py:913)
#   RADIUS=false  fluid.yaml bem.deformed_radius  true -> false   (fluid.yaml.in:44; fsi_participant.py:912)
#   PRECURVE=false fluid.yaml bem.deformed_precurve true -> false (fluid.yaml.in:45; fsi_participant.py:1045, default false in the participant)
#   ONEWAY=true   all three false (loads on the undeformed geometry, the shell still integrates the real mass under them)
#   ZETA=<z>      solid.yaml solver.damping.zeta 0.03 -> <z> (modes 1-2, Rayleigh auto at start)
#   TWSCALE=<x>   fluid.yaml bem.twist_feedback_scale <x> (new key of T19, fsi_participant.py _twist_feedback_scale; default absent = 1.0 = T18 r0 byte-identical); needs a $SNAP that carries the key
# OUT default t20, --output dir logs/l5_twoway/t20/, TMPDIR job dir l5_t20.  GATE_ONLY=true builds the meshes through the run path and stops (gate_t17.py of T17, read-only).
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t20/t20-%x-%j.out
# usage (repo root):
#   SNAP=$SCRATCH/tmp/l5_t20/snap
#   sbatch --partition=<p> --ntasks=8 --time=<t> --job-name=l5t19_<tag> \
#          --export=ALL,SNAP=$SNAP,TAG=<tag>,N=15,WF=false,MAXT=30,OUT=t20,CONE=true[,ONEWAY=true|TWIST=false|RADIUS=false|PRECURVE=false|ZETA=0.10|TWSCALE=-1] scripts/slurm/l5_t20_run.sbatch
# Output: $SCRATCH/l5_twoway/$OUT/<tag>-<jobid>/ (bem_fsi_results/bem_report.csv + <t>/bem_sectional.csv, results/, *.log, case/).
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell   # templates and aeroenv.sh unchanged since T15; the code under test is $SNAP/src
: "${CONE:=true}" "${OUT:=t20}" "${PRECURVE:=true}" "${TWIST:=true}" "${RADIUS:=true}" "${ONEWAY:=false}" "${ZETA:=0.03}" "${WEBMIN:=0.001}" "${GATE_ONLY:=false}" "${RIGID:=false}" "${TWSCALE:=}" "${SV:=true}" "${PRESWEEP:=}" "${FOLLOW:=}" "${TWEST:=}" "${DRY:=false}"
: "${SNAP:?set SNAP to the frozen src snapshot}" "${TAG:?set TAG}" "${N:?set N (chord divisions)}" "${WF:?set WF true|false}" "${MAXT:?set MAXT (s)}"
REPO=$PWD
if ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then :; else
  echo "snapshot $SNAP carries no _aeroelast .so (the shim would shadow the venv package or import nothing)"; exit 2
fi
export TMPDIR=$SCRATCH/tmp/l5_t20/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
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
if [ "${ZHOU00:-false}" = true ]; then
  # L76: Zhou et al. 2025 configuration (tilt 0, precone 0), the Zhou-secondary case of fluid.yaml.in:39-40; a straight structure, so CONE=false
  [ "$CONE" = false ] || { echo "ZHOU00=true needs CONE=false (precone 0: nothing to cone)"; exit 2; }
  sed -i -e 's|^\(  tilt:\) -6.0 .*$|\1 0.0                       # ZHOU00 (L76): Zhou et al. 2025 configuration, labelled, never mixed with the deck runs|' \
         -e 's|^\(  precone:\) -4.0 .*$|\1 0.0                    # ZHOU00 (L76): Zhou et al. 2025 configuration|' "$RUN/case/fluid.yaml"
  [ "$(grep -c '^  tilt: 0.0 \|^  precone: 0.0 ' "$RUN/case/fluid.yaml")" = 2 ] || { echo "ZHOU00: tilt/precone did not reach 0.0 in $RUN/case/fluid.yaml"; exit 3; }
fi
# K_G key of the generated case = KGU (default false: reference coordinates, l5-two-way L84, T29); set in both directions so an old snapshot template cannot decide it
case "${KGU:-false}" in true|false) sed -i "s|kg_use_deformed_coords: [a-z]*|kg_use_deformed_coords: ${KGU:-false}|" "$RUN/case/solid.yaml";; *) echo "KGU must be true or false"; exit 2;; esac
# T32 (S15): gravity in the solid, default OFF (the template line is left untouched). Fixed vector, no free value: [0, 0, -9.81] with rotation_axis [0, 1, 0] (the convention of tests/IEA15MW/ab_test/solid_yaml.yaml)
case "${GRAVITY:-false}" in
  true)
    sed -i -e 's|^\(    gravity:\) \[0.0, 0.0, 0.0\]      # gravity off$|\1 [0.0, 0.0, -9.81]   # GRAVITY=true (T32, S15): global frame, rotated to the blade frame by R^T(theta) each step|' \
           -e '2s|gravity off,|gravity ON (T32),|' "$RUN/case/solid.yaml"
    [ "$(grep -c '^    gravity: \[0.0, 0.0, -9.81\]' "$RUN/case/solid.yaml")" = 1 ] || { echo "GRAVITY: the gravity line did not reach $RUN/case/solid.yaml"; exit 3; };;
  false) ;;
  *) echo "GRAVITY must be true or false"; exit 2;;
esac
# T17: the web-end thickness floor, in BOTH yamls (the fluid participant and the solid build their own mesh with the same generator block)
if [ "$WEBMIN" != none ]; then sed -i 's|^\( *\)chord_divisions: \(.*\)$|\1chord_divisions: \2\n\1web_min_thickness: '"$WEBMIN"'   # T17 (L43): total-thickness floor of the web elements at the free end [m]|' "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"; fi
grep -n "tip_cap\|kg_use_deformed_coords\|web_min_thickness" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
if [ "$ONEWAY" = true ]; then TWIST=false; RADIUS=false; PRECURVE=false; PRESWEEP=false; fi
if [ "$PRECURVE" = false ]; then sed -i 's|^\(  deformed_precurve:\) true|\1 false|' "$RUN/case/fluid.yaml"; fi
if [ "$TWIST" = false ]; then sed -i 's|^\(  deformed_twist:\) true|\1 false|' "$RUN/case/fluid.yaml"; fi
if [ "$RADIUS" = false ]; then sed -i 's|^\(  deformed_radius:\) true|\1 false|' "$RUN/case/fluid.yaml"; fi
case "$PRESWEEP" in true|false|"") ;; *) echo "PRESWEEP=$PRESWEEP must be true, false or unset"; exit 2;; esac
if [ "$PRESWEEP" = false ]; then
  # the edge channel off, written explicitly (the key defaults to true): no snapshot check, an older snapshot ignores it
  sed -i 's|^\(  deformed_precurve:.*\)$|\1\n  deformed_presweep: false        # the edge channel off (default true)|' "$RUN/case/fluid.yaml"
  grep -q "^  deformed_presweep: false" "$RUN/case/fluid.yaml" || { echo "deformed_presweep did not reach $RUN/case/fluid.yaml"; exit 3; }
fi
if [ "$PRESWEEP" = true ]; then
  # T51: the edge channel, next to deformed_precurve; needs a $SNAP that carries the key (T50, commit 4e8b57f4)
  grep -q "deformed_presweep" "$SNAP/src/aeroelast/solvers/bem/fsi_participant.py" || { echo "snapshot $SNAP has no bem.deformed_presweep"; exit 2; }
  sed -i 's|^\(  deformed_precurve:.*\)$|\1\n  deformed_presweep: true         # T51 (S7): BEM presweep = reference sweep + edge displacement toward the trailing edge|' "$RUN/case/fluid.yaml"
  grep -q "^  deformed_presweep: true" "$RUN/case/fluid.yaml" || { echo "deformed_presweep did not reach $RUN/case/fluid.yaml"; exit 3; }
fi
case "$FOLLOW" in true|false|"") ;; *) echo "FOLLOW=$FOLLOW must be true, false or unset"; exit 2;; esac
if [ "$FOLLOW" = true ]; then
  # T58: the follower load direction, next to deformed_precurve; needs a $SNAP that carries the key and the deformed precurve channel
  grep -q "deformed_load_direction" "$SNAP/src/aeroelast/solvers/bem/fsi_participant.py" || { echo "snapshot $SNAP has no bem.deformed_load_direction"; exit 2; }
  [ "$PRECURVE" = true ] || { echo "FOLLOW=true needs PRECURVE=true (ONEWAY=true switches it off)"; exit 2; }
  sed -i 's|^\(  deformed_precurve:.*\)$|\1\n  deformed_load_direction: true   # T58 (S5 S11): Np rides the normal of the DEFORMED flap-plane axis the BEM is given (flap plane only)|' "$RUN/case/fluid.yaml"
  grep -q "^  deformed_load_direction: true" "$RUN/case/fluid.yaml" || { echo "deformed_load_direction did not reach $RUN/case/fluid.yaml"; exit 3; }
fi
case "$TWEST" in box_skin|"") ;; *) echo "TWEST=$TWEST must be box_skin or unset"; exit 2;; esac
if [ "$TWEST" = box_skin ]; then
  # T61: the box_skin twist estimator, next to deformed_twist; needs a $SNAP that carries the key and the deformed twist channel
  grep -q "twist_estimator" "$SNAP/src/aeroelast/solvers/bem/fsi_participant.py" || { echo "snapshot $SNAP has no bem.twist_estimator"; exit 2; }
  [ "$TWIST" = true ] || { echo "TWEST=box_skin needs TWIST=true (ONEWAY=true switches it off)"; exit 2; }
  sed -i 's|^\(  deformed_twist:.*\)$|\1\n  twist_estimator: box_skin   # T61 (S5 S11): section rotation read on the skin between the outer web junctions (not the T53 box); ring fallback where there is no junction window|' "$RUN/case/fluid.yaml"
  grep -q "^  twist_estimator: box_skin" "$RUN/case/fluid.yaml" || { echo "twist_estimator did not reach $RUN/case/fluid.yaml"; exit 3; }
fi
if [ -n "$TWSCALE" ]; then
  # T19: new opt-in key, inserted after bem.deformed_twist (a number only: the participant rejects anything non-finite at construction)
  if ! printf '%s' "$TWSCALE" | grep -Eq '^[-+]?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$'; then echo "TWSCALE=$TWSCALE is not a plain number"; exit 2; fi
  sed -i 's|^\(  deformed_twist:.*\)$|\1\n  twist_feedback_scale: '"$TWSCALE"'   # T19 (S9): multiplies only the elastic twist fed to the BEM; 1.0 = unchanged|' "$RUN/case/fluid.yaml"
  grep -q "^  twist_feedback_scale: $TWSCALE" "$RUN/case/fluid.yaml" || { echo "twist_feedback_scale did not reach $RUN/case/fluid.yaml"; exit 3; }
fi
case "$SV" in true|false) ;; *) echo "SV=$SV must be true or false"; exit 2;; esac
if [ "$SV" = false ]; then
  # The exchange is the default since L62 (key absent = on, Velocity in the template); SV=false switches the three places off together
  sed -i 's|^\(  deformed_twist:.*\)$|\1\n  structural_velocity: false   # SV=false: BEM inflow without the blade structural velocity|' "$RUN/case/fluid.yaml"
  grep -q "^  structural_velocity: false" "$RUN/case/fluid.yaml" || { echo "structural_velocity did not reach $RUN/case/fluid.yaml"; exit 3; }
  sed -i 's|^\(    send_omega_to_precice: true.*\)$|\1\n    send_velocity_to_precice: false   # SV=false: the solid does not write the interface velocity|' "$RUN/case/solid.yaml"
  grep -q "^    send_velocity_to_precice: false" "$RUN/case/solid.yaml" || { echo "send_velocity_to_precice did not reach $RUN/case/solid.yaml"; exit 3; }
fi
if [ "$ZETA" != 0.03 ]; then sed -i 's|^\(    zeta:\) 0.03|\1 '"$ZETA"'|' "$RUN/case/solid.yaml"; fi
grep -n "deformed_\|twist_estimator\|twist_feedback_scale\|structural_velocity\|write_vtu" "$RUN/case/fluid.yaml"
grep -n "zeta\|mode_i\|mode_j\|send_velocity" "$RUN/case/solid.yaml"
diff <(sed -e "s|@REPO@|$REPO|g" -e "s|@N@|$N|g" -e "s|@WF@|$WF|g" "$SNAP/tools/l5tw_t5_cases/fluid.yaml.in") "$RUN/case/fluid.yaml" | grep '^[<>]' | cut -c1-160 | sed 's/^/case diff fluid: /'
diff <(sed -e "s|@REPO@|$REPO|g" -e "s|@N@|$N|g" "$SNAP/tools/l5tw_t5_cases/solid.yaml.in") "$RUN/case/solid.yaml" | grep '^[<>]' | cut -c1-160 | sed 's/^/case diff solid: /'
grep -n "cone_structure" "$RUN/case/fluid.yaml" "$RUN/case/solid.yaml"
sed -e "s|@MAXT@|$MAXT|g" "$SNAP/tools/l5tw_t5_cases/precice-config.xml.in" > "$RUN/case/precice-config.xml"
X=$RUN/case/precice-config.xml
chk() { [ "$(grep -c -- "$2" "$X")" = "$1" ] || { echo "precice-config.xml: expected $1 x '$2', found $(grep -c -- "$2" "$X")"; exit 3; }; }
if [ "$SV" = false ]; then
  sed -i '/"Velocity"/d' "$X"
  chk 0 '"Velocity"'
else
  # the template carries Velocity: 1 declaration, 2 mesh uses, 1 read (Fluid), 1 write (Solid), 1 exchange; none in the convergence measures or the IQN data list
  chk 1 '<data:vector name="Velocity" />'
  chk 2 '<use-data name="Velocity" />'
  chk 1 '<read-data name="Velocity" mesh="Fluid-Mesh" />'
  chk 1 '<write-data name="Velocity" mesh="Solid-Mesh" />'
  chk 1 '<exchange data="Velocity" mesh="Solid-Mesh" from="Solid" to="Fluid" />'
  chk 6 '"Velocity"'
fi
chk 2 'name="Displacement" mesh="Solid-Mesh"'
# T24 C (L75): coupling convergence limit from CONVLIM (default 1e-4 = production template)
CONVLIM=${CONVLIM:-1e-4}
sed -i 's|relative-convergence-measure limit="1e-4"|relative-convergence-measure limit="'"$CONVLIM"'"|' "$X"
chk 2 "relative-convergence-measure limit=\"$CONVLIM\" data=\""
diff <(sed -e "s|@MAXT@|$MAXT|g" "$SNAP/tools/l5tw_t5_cases/precice-config.xml.in") "$RUN/case/precice-config.xml" | grep '^[<>]' | cut -c1-160 | sed 's/^/case diff precice: /'
if [ "$DRY" = true ]; then echo "DRY=true: case generated in $RUN/case (sv=$SV), nothing launched"; exit 0; fi

export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 RUST_LOG=${RUST_LOG:-info}
export PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 >/dev/null 2>&1 || true
cd "$RUN"
echo "job ${SLURM_JOB_ID:-login} tag=$TAG sv=$SV presweep=${PRESWEEP:-unset(default)} follow=${FOLLOW:-unset(off)} twest=${TWEST:-unset(ring)} cone=$CONE twist=$TWIST radius=$RADIUS precurve=$PRECURVE oneway=$ONEWAY zeta=$ZETA twist_feedback_scale=${TWSCALE:-unset(1.0)} N=$N wall_flow=$WF web_min=$WEBMIN max-time=$MAXT gate_only=$GATE_ONLY snapshot=$SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo 'commit file absent')) run=$RUN start $(date -Is)"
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
        print('fluid bem flags:', {k: cfg['bem'].get(k) for k in ('structural_velocity', 'twist_feedback_scale', 'deformed_twist', 'deformed_radius', 'deformed_precurve', 'deformed_presweep', 'deformed_load_direction', 'cone_structure', 'wall_flow_realisation', 'tilt', 'precone', 'wind_speed', 'shear_exp')})
" 2>&1 | grep -v -i "$FILTER"

if [ "$GATE_ONLY" = true ]; then
  # the gate: the run meshes through the run path (fluid: run_bem_fsi._build_mesh; solid: the same generator block, rcm), and the web-floor report
  G=$REPO/logs/l5_twoway/t17; G18=$REPO/logs/l5_twoway/t20
  mkdir -p "$G18/case_N$N" && cp "$RUN"/case/fluid.yaml "$RUN"/case/solid.yaml "$G18/case_N$N/"
  "$REPO/scripts/aeroenv.sh" python -u "$G/gate_t17.py" case/fluid.yaml case/solid.yaml 2>&1 | grep -v -i "$FILTER"
  if [ "$RIGID" = true ]; then
    "$REPO/scripts/aeroenv.sh" python -u "$REPO/tools/l5tw_t5_rigid.py" case/fluid.yaml "$G18/rigid_cone_N${N}_t19.json" 2>&1 | grep -v -i "$FILTER" | tail -n 5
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
