#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=02:00:00
#SBATCH --output=logs/l5_twoway/t9/t9-%x-%j.out
# L5 two-way T9 eigen gap (odd/tasks/l5-two-way.md S8.1 S2): smallest eigenpairs of K_T along the parked channel-a path; tools/l5tw_t9_eig.py.
# Frozen source: git archive HEAD src/aeroelast (the tracked src/_aeroelast shim is left out: it shadows the venv extension).
# usage (repo root): T9_TAG=_eig sbatch --partition=sequana_cpu --time=01:30:00 --job-name=l5t9e scripts/slurm/l5_t9_eig.sbatch 8 --u04 logs/l5_twoway/t9/t9_N8_item4_u04.npz
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${1:-8}; shift || true
SNAP=${SNAP:-$SCRATCH/tmp/l5_t9/snap-c2359195}
export TMPDIR=$SCRATCH/tmp/l5_t9/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
out=logs/l5_twoway/t9
mkdir -p "$out"
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot $SNAP extra=[$*] start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t9_eig.py "$N" "$out/t9_N${N}${T9_TAG:-}.json" "$@" 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  > "$out/t9_N${N}${T9_TAG:-}.log"
tail -n 40 "$out/t9_N${N}${T9_TAG:-}.log" | cut -c1-600
echo "end $(date -Is)"
