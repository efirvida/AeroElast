#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t71/rigid-%x-%j.out
# L5 T71 (odd/tasks/l5-two-way.md T71, S5 S11 S15): the CCBlade rigid twin of the Zhou 0/0 N20 run on the corrected projector (same BEM, zero displacement, no velocity), tools/l5tw_t5_rigid.py, on the T69 snapshot (HEAD 1d906bfa, read only).
# Recipe of scripts/slurm/l5_t69_rigid.sbatch (from l5_t22_rigid.sbatch).  The fluid.yaml is the CASE of the T71 run: the dry look of scripts/slurm/l5_t71_run.sbatch generated it with the same generator and a copy is kept in logs/l5_twoway/t71/dry_case/
# (absolute paths inside, so the copy is usable as is); when RUN is given the job checks that the run's own case/fluid.yaml is byte-identical to it (exit 6 otherwise).  The yaml is checked to be the Zhou configuration (tilt 0.0, precone 0.0, no cone_structure: exit 3).
# Gate G-M: node / element counts 33091 / 33138 (the merged gmsh N20 coupling mesh of T23 and of the old twin 11780192; exit 7 otherwise).  Information, not a gate: the old twin logs/l5_twoway/zhou/rigid_zhou00_N20.json (T22 snapshot) against this one;
# the CCBlade rigid integral does not depend on the mesh or on the projector, so the expected difference is round-off (T69: 1e-16 relative between the N20 and N30 coned twins); a larger one is a FINDING, reported.
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=t71_rigid --export=ALL,RUN=$SCRATCH/l5_twoway/t71/<tag>-<jobid> scripts/slurm/l5_t71_rigid.sbatch    (RUN optional; the twin does not depend on the run, only on the case)
#   [CASE=<dir with fluid.yaml> SNAP=<snapshot> OUTJSON=<json>]
# Output: logs/l5_twoway/t71/rigid_zhou00_N20_t71.json
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${CASE:=logs/l5_twoway/t71/dry_case}" "${SNAP:=$SCRATCH/tmp/l5_t69/snap}" "${OUTJSON:=logs/l5_twoway/t71/rigid_zhou00_N20_t71.json}" "${OLDTWIN:=logs/l5_twoway/zhou/rigid_zhou00_N20.json}"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then echo "snapshot $SNAP carries no _aeroelast .so"; exit 2; fi
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t71/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src:$PWD
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T71 rigid twin of the case $CASE, snapshot $SNAP ($(head -c 160 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
grep -n "chord_divisions\|web_min_thickness\|tip_cap\|cone_structure\|tilt:\|precone:\|twist_estimator\|deformed_load_direction\|deformed_presweep" "$CASE/fluid.yaml"
[ "$(grep -c '^  tilt: 0.0 \|^  precone: 0.0 ' "$CASE/fluid.yaml")" = 2 ] && ! grep -q cone_structure "$CASE/fluid.yaml" || { echo "$CASE/fluid.yaml is not the Zhou 0/0 straight case"; exit 3; }
if [ -n "${RUN:-}" ]; then
  if diff -q "$RUN/case/fluid.yaml" "$CASE/fluid.yaml" >/dev/null; then echo "case/fluid.yaml of $RUN is byte-identical to $CASE/fluid.yaml"; else echo "case/fluid.yaml of $RUN DIFFERS from $CASE/fluid.yaml"; exit 6; fi
fi
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILTER"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
scripts/aeroenv.sh python -u tools/l5tw_t5_rigid.py "$CASE/fluid.yaml" "$OUTJSON" 2>&1 | grep -v -i "$FILTER" | tail -n 20
[ -s "$OUTJSON" ] && [ "$(stat -c %Y "$OUTJSON")" -ge "$(date -d '-15 minutes' +%s)" ] || { echo "$OUTJSON not written"; exit 1; }
scripts/aeroenv.sh python -I - "$OUTJSON" "$OLDTWIN" <<'PY'
import json, sys
new, old = (json.load(open(p)) for p in sys.argv[1:3])
print("T71 rigid: nodes", new["nodes"], "elements", new["elements"], "thrust_N", new["thrust_N"], "torque_Nm", new["torque_Nm"], "power_W", new["power_W"], "weights", new["section_weights_mode"], "tilt", new["bem_cfg"]["tilt"], "precone", new["bem_cfg"]["precone"])
print("T71 rigid vs the old twin 11780192 (information, relative):", {k: (new[k] - old[k]) / old[k] for k in ("thrust_N", "torque_Nm", "power_W")}, "| old nodes", old["nodes"], "elements", old["elements"])
if (new["nodes"], new["elements"]) != (33091, 33138):
    print("T71 GATE G-M FAILED: expected 33091 / 33138"); sys.exit(7)
print("T71 GATE G-M PASS: 33091 nodes / 33138 elements")
PY
rc=$?; echo "end $(date -Is) rc $rc"; exit "$rc"
