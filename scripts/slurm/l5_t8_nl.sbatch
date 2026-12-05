#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=04:00:00
#SBATCH --output=logs/l5_twoway/t8/t8-%x-%j.out
# L5 two-way T8 (odd/tasks/l5-two-way.md S2 S5, user L12): the existing total-Lagrangian static path (assemble_fint / assemble_kt Newton) on the
# rotating IEA-15 shell blade under the min-norm rated load and its force channel; tools/l5tw_t8_run.py.  Frozen source: git archive HEAD src.
# usage (repo root, after `mkdir -p logs/l5_twoway/t8/run`):
#   sbatch --partition=sequana_cpu --job-name=l5t8N20 scripts/slurm/l5_t8_nl.sbatch [N] [extra args of l5tw_t8_run.py ...]
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${1:-20}; shift || true
SNAP=${SNAP:-$SCRATCH/tmp/l5_t8/953d0d7c}
export TMPDIR=$SCRATCH/tmp/l5_t8/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
out=logs/l5_twoway/t8/run
mkdir -p "$out"
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot $SNAP extra=[$*] start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t8_run.py "$N" "$out/t8_N${N}${T8_TAG:-}.json" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat "$@" 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  > "$out/t8_N${N}${T8_TAG:-}.log"
tail -n 40 "$out/t8_N${N}${T8_TAG:-}.log"
echo "end $(date -Is)"
