#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:20:00
#SBATCH --output=logs/l5_twoway/t17/t17-%x-%j.out
# L5 two-way T17: cross-application of the CONED T17 N20 run's mean loads (stepper mass fix ca7ff689 + web_min_thickness 0.001 + ring-topology fix ecd4e826) and of the AeroDyn mean loads
# on the coned shell and BeamDyn SONATA (tools/l5tw_t5f_cross.py).  Copy of l5_t15_cross.sbatch: T17 paths and snapshot only; the cross shell is the RUN mesh (--run-case-solid).
# Inputs: logs/l5_twoway/t17/n20_means.npz (python tools/l5tw_t5f_core.py $SCRATCH/l5_twoway/t17/n20-11777597 <npz>: last-revolution snapshot means, 54/56/58/60 s), the OpenFAST rerun with Mm of T5d.
# NOTE (T17 N20): the run is on a growing flap limit cycle at 60 s (logs/l5_twoway/t17/settle.md), so those "mean loads" are 4-snapshot samples of an oscillation, not a steady state.
# Source: the snapshot the T17 runs used (HEAD 8be48220 src + mass-fix .so, $SCRATCH/tmp/l5_t17/snap).
# usage (repo root): sbatch --partition=sequana_cpu_dev --job-name=t17_cross scripts/slurm/l5_t17_cross.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t17/snap}
export TMPDIR=$SCRATCH/tmp/l5_t17/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
echo "job ${SLURM_JOB_ID:-login} snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means logs/l5_twoway/t17/n20_means.npz --of-run "$W/t5d/of_flex/run.out" \
  --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/t17/bd-${SLURM_JOB_ID:-login$$}" --run-case-solid "$W/t17/n20-11777597/case/solid.yaml" --out logs/l5_twoway/t17/cross_n20.json 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
