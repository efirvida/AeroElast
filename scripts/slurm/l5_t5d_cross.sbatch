#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=02:00:00
#SBATCH --output=logs/l5_twoway/t5d/t5d-%x-%j.out
# L5 two-way T5d (odd/tasks/l5-two-way.md S5 S2, L27): one-way cross-application of the mean loads of the T5 N20 run and of OpenFAST/AeroDyn on our rotating
# shell (straight = the T5 configuration, and coned = bem.cone_structure) and on BeamDyn SONATA (linear and nonlinear, root coned 0 / 4 deg); tools/l5tw_t5d_cross.py.
# Frozen source: the T5 snapshot (git archive d413157e src).  Inputs (login node, before): tools/l5tw_t5d_means.py -> $SCRATCH/l5_twoway/t5d/n20_means.npz;
# the OpenFAST SONATA rerun with Mm in $SCRATCH/l5_twoway/t5d/of_flex.
# usage (repo root):  sbatch --partition=sequana_cpu --job-name=l5t5d_cross scripts/slurm/l5_t5d_cross.sbatch [extra args of l5tw_t5d_cross.py]
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t5/d413157e}
export TMPDIR=$SCRATCH/tmp/l5_t5d/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
out=logs/l5_twoway/t5d
W=$SCRATCH/l5_twoway/t5d
echo "job ${SLURM_JOB_ID:-login} snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null || echo 'commit file absent')) extra=[$*] start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t5d_cross.py --means "$W/n20_means.npz" --of-run "$W/of_flex/run.out" \
  --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/bd-${SLURM_JOB_ID:-login$$}" --out "$out/cross${T5D_TAG:-}.json" "$@" 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
