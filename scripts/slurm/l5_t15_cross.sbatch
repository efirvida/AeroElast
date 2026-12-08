#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:40:00
#SBATCH --output=logs/l5_twoway/t15/t15-%x-%j.out
# L5 two-way T15: cross-application of the CONED T15 N20 run's (merged gmsh-mesh-quality mesh) mean loads and of the AeroDyn mean loads on the coned shell and BeamDyn SONATA (tools/l5tw_t5f_cross.py).
# Inputs: $SCRATCH/l5_twoway/t15/n20_means.npz (python tools/l5tw_t5f_core.py $SCRATCH/l5_twoway/t15/n20-11775044 <npz>: the T15 cases write no per-window fields), the OpenFAST rerun with Mm of T5d.
# The cross shell is the RUN mesh (--run-case-solid: GmshBladeMesh of the run's case/solid.yaml, web-aware inset + tip cap, coned as the run), not the v2 raw mesh (job 11775743 failed the mesh guard, L38).
# Source: the snapshot the T15 runs used (HEAD 0c8ffe34 src + K_G-fix .so, $SCRATCH/tmp/l5_t15/snap).
# usage (repo root): sbatch --partition=sequana_cpu --job-name=t15_cross scripts/slurm/l5_t15_cross.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t15/snap}
export TMPDIR=$SCRATCH/tmp/l5_t15/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
echo "job ${SLURM_JOB_ID:-login} snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means "$W/t15/n20_means.npz" --of-run "$W/t5d/of_flex/run.out" \
  --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/t15/bd-${SLURM_JOB_ID:-login$$}" --run-case-solid "$W/t15/n20-11775044/case/solid.yaml" --out logs/l5_twoway/t15/cross_n20.json 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
