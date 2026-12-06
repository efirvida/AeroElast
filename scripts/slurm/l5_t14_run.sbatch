#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t14/t14-%x-%j.out
# L5 two-way T14: split of the r/R 0.6 linear-structure twist gap (tools/l5tw_t14_run.py), coned shell + BeamDyn SONATA, T5f mean loads.
# Inputs: $SCRATCH/l5_twoway/t5f/n<N>_means.npz (python tools/l5tw_t5f_core.py <run dir> <npz>), the SONATA BeamDyn blade of T3.
# Source: the snapshot the T5f runs used (a4263fb9 src + write_vtu fix + K_G-fix .so, $SCRATCH/tmp/l5_t5f/snap).
# usage (repo root, N20 < 20 min): sbatch --partition=sequana_cpu_dev --job-name=t14_n20 scripts/slurm/l5_t14_run.sbatch
#        (N30: sbatch --partition=sequana_cpu --ntasks=12 --time=02:00:00 --job-name=t14_n30 --export=ALL,N=30 scripts/slurm/l5_t14_run.sbatch)
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${N:-20}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t5f/snap}
export TMPDIR=$SCRATCH/tmp/l5_t14/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=$N
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null | head -c 120 || echo no COMMIT file)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t14_run.py --means "$W/t5f/n${N}_means.npz" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat \
  --work "$TMPDIR/bd" --chord-divisions "$N" --out logs/l5_twoway/t14/run_n${N}.json 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
