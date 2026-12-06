#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t5f/t5f-%x-%j.out
# L5 two-way T5f: cross-application of the CONED T5f N20 run's mean loads and of the AeroDyn mean loads on the coned shell and BeamDyn SONATA (tools/l5tw_t5f_cross.py).
# Inputs: $SCRATCH/l5_twoway/t5f/n20_means.npz (python tools/l5tw_t5f_core.py <run dir> <npz>: the T5f cases write no per-window fields), the OpenFAST rerun with Mm of T5d.
# Source: the snapshot the T5f runs used (a4263fb9 src + write_vtu fix + K_G-fix .so, $SCRATCH/tmp/l5_t5f/snap).
# usage (repo root): sbatch --partition=sequana_cpu --job-name=t5f_cross scripts/slurm/l5_t5f_cross.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t5f/snap}
export TMPDIR=$SCRATCH/tmp/l5_t5f/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
echo "job ${SLURM_JOB_ID:-login} snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means "$W/t5f/n20_means.npz" --of-run "$W/t5d/of_flex/run.out" \
  --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/t5f/bd-${SLURM_JOB_ID:-login$$}" --out logs/l5_twoway/t5f/cross_n20.json 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
