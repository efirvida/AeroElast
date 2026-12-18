#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t70/rigid-%x-%j.out
# L5 T70 (odd/tasks/l5-two-way.md T70, S5 S6 S11): the CCBlade rigid twin of the N15 run (same BEM, zero displacement, no velocity), tools/l5tw_t5_rigid.py, on the T69 snapshot SHARED with the N30 run ($SCRATCH/tmp/l5_t69/snap, HEAD 1d906bfa, the corrected projector; read only).  Same recipe as scripts/slurm/l5_t22_rigid.sbatch.
# The fluid.yaml is the CASE of the N15 production run (the dry look of scripts/slurm/l5_t70_run.sbatch generated it with the same generator; the run's own case/fluid.yaml is byte-identical, checked by the job below when RUN is given),
# so the mesh is the run's: GmshBladeMesh chord-scaled N15, tip_cap default, web_min_thickness 0.001, cone_structure true.  Output: node / element count (gate G-M: 19803 / 19843, the fluid coupling subset recorded by the T18 gate job 11777887 for N15; equal to the node / element counts the nodal step prints), thrust / torque / power of the rigid rotor (mesh-independent: equal to the N20 twin).
# usage (repo root): sbatch --partition=sequana_cpu_dev --job-name=t70_rigid scripts/slurm/l5_t70_rigid.sbatch   [CASE=<dir with fluid.yaml> RUN=<run dir to compare the case with> SNAP=<snapshot> OUTJSON=<json>]
set -uo pipefail
export PYTHONDONTWRITEBYTECODE=1   # the shared T69 snapshot is read only
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${CASE:?CASE = directory with the N15 fluid.yaml (the dry-look case or the case of the run)}" "${SNAP:=$SCRATCH/tmp/l5_t69/snap}" "${OUTJSON:=logs/l5_twoway/t70/rigid_cone_N15_t70.json}"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then echo "snapshot $SNAP carries no _aeroelast .so"; exit 2; fi
export TMPDIR=$SCRATCH/tmp/l5_t70/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src:$PWD
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T70 rigid twin of the case $CASE, snapshot $SNAP ($(head -c 160 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
grep -n "chord_divisions\|web_min_thickness\|tip_cap\|cone_structure\|twist_estimator\|deformed_load_direction" "$CASE/fluid.yaml"
if [ -n "${RUN:-}" ]; then
  if diff -q "$RUN/case/fluid.yaml" "$CASE/fluid.yaml" >/dev/null; then echo "case/fluid.yaml of $RUN is byte-identical to $CASE/fluid.yaml"; else echo "case/fluid.yaml of $RUN DIFFERS from $CASE/fluid.yaml"; exit 6; fi
fi
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILTER"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
scripts/aeroenv.sh python -u tools/l5tw_t5_rigid.py "$CASE/fluid.yaml" "$OUTJSON" 2>&1 | grep -v -i "$FILTER" | tail -n 20
[ -s "$OUTJSON" ] && [ "$(stat -c %Y "$OUTJSON")" -ge "$(date -d '-15 minutes' +%s)" ] || { echo "$OUTJSON not written"; exit 1; }
scripts/aeroenv.sh python -I -c "import json; d = json.load(open('$OUTJSON')); print('T70 rigid: nodes', d['nodes'], 'elements', d['elements'], 'thrust_N', d['thrust_N'], 'torque_Nm', d['torque_Nm'], 'power_W', d['power_W'], 'weights', d['section_weights_mode'])"
echo "end $(date -Is)"
