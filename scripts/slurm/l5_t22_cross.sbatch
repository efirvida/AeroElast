#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t22/t22-%x-%j.out
# L5 T22 (odd/tasks/l5-two-way.md T22, S5): cross-application of the settled N30 structural-velocity run 11779446 (last-revolution means 54-60 s) and of the AeroDyn mean loads on the coned shell and BeamDyn SONATA
# (tools/l5tw_t5f_cross.py).  Copy of l5_t17_cross.sbatch with the T22 paths; the cross shell is the RUN mesh (--run-case-solid), the source is the snapshot the run used (read-only).
# Inputs: logs/l5_twoway/t22/n30_means.npz (python tools/l5tw_t5f_core.py <run dir> <npz>), the OpenFAST rerun with Mm of T5d.
# usage (repo root): sbatch --partition=sequana_cpu_dev --job-name=t22_cross scripts/slurm/l5_t22_cross.sbatch   [RUN=<run dir> SNAP=<snapshot>]
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${RUN:=$SCRATCH/l5_twoway/t22/n30_sv_on-11779446}" "${SNAP:=$SCRATCH/tmp/l5_t22/snap}"
export TMPDIR=$SCRATCH/tmp/l5_t22/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
echo "job ${SLURM_JOB_ID:-login} cross of $RUN, snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means logs/l5_twoway/t22/n30_means.npz --of-run "$W/t5d/of_flex/run.out" \
  --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/t22/bd-${SLURM_JOB_ID:-login$$}" --run-case-solid "$RUN/case/solid.yaml" --out logs/l5_twoway/t22/cross_n30.json 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
