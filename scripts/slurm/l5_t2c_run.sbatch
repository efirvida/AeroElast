#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=03:00:00
#SBATCH --output=logs/l5_twoway/t2c/t2c-%x-%j.out
# L5 two-way T2 cause (odd/tasks/l5-two-way.md S2 S5 S6, user L10): load-channel split (force at the BeamDyn axis / moment / residual), shell
# (both realisations) and BeamDyn (deck, SONATA) on gmsh chord-scaled N, rated and parked.  tools/l5tw_t2c_run.py.
# usage (repo root, after `mkdir -p logs/l5_twoway/t2c/run`):
#   sbatch --partition=sequana_cpu --job-name=l5t2cN20 scripts/slurm/l5_t2c_run.sbatch [N]
# Frozen source: the T20 snapshot (git archive b43aa73a src), so the shell numbers are those of logs/l5_twoway/t2/run (N20).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${1:-20}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t20/b43aa73a}
export TMPDIR=$SCRATCH/tmp/l5_t2c/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
out=logs/l5_twoway/t2c/run
mkdir -p "$out"
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot $SNAP start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t2c_run.py "$N" "$out/t2c_N${N}.json" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat 2>&1 \
  | grep -v "^\s*$" | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  | tail -n 80
echo "end $(date -Is)"
