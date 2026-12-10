#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t23/t23-%x-%j.out
# L5 T23 (odd/tasks/l5-two-way.md T23, S5): the rigid twin of the settled N20 structural-velocity run 11778983 (same BEM, zero displacement and no velocity), tools/l5tw_t5_rigid.py.
# Same mesh and settings as the flexible run: the fluid.yaml is the run's OWN case/fluid.yaml (GmshBladeMesh N20, tip_cap default, web_min_thickness 0.001, cone_structure true, precurve/twist/radius/structural_velocity
# keys irrelevant at zero displacement) and the source is the snapshot the run used (read-only), so only the missing displacement differs.
# usage (repo root): sbatch --partition=sequana_cpu_dev --job-name=t23_rigid scripts/slurm/l5_t23_rigid.sbatch   [RUN=<run dir> SNAP=<snapshot> OUTJSON=<json>]
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${RUN:=$SCRATCH/l5_twoway/t20/n20_sv_on-11778983}" "${SNAP:=$SCRATCH/tmp/l5_t20/snap}" "${OUTJSON:=logs/l5_twoway/t23/rigid_cone_N20_t23.json}"
export TMPDIR=$SCRATCH/tmp/l5_t23/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then echo "snapshot $SNAP carries no _aeroelast .so"; exit 2; fi
export PYTHONPATH=$SNAP/src:$PWD
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} rigid twin of $RUN, snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
grep -n "chord_divisions\|web_min_thickness\|tip_cap\|cone_structure\|structural_velocity" "$RUN/case/fluid.yaml"
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
scripts/aeroenv.sh python -c "import aeroelast, _aeroelast; print('aeroelast from', aeroelast.__file__, '| _aeroelast from', _aeroelast.__file__)" 2>&1 | grep -v -i "$FILTER"
scripts/aeroenv.sh python -u tools/l5tw_t5_rigid.py "$RUN/case/fluid.yaml" "$OUTJSON" 2>&1 | grep -v -i "$FILTER" | tail -n 20
echo "end $(date -Is)"
