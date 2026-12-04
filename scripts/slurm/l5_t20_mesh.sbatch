#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=03:00:00
#SBATCH --output=logs/l5_oneway/t20/t20-%x-%j.out
# L5 one-way mesh convergence (odd/tasks/l5-one-way.md T20, S7). One chord division N per job.
# usage (from the repo root, after `mkdir -p logs/l5_oneway/t20`):
#   SNAP=$SCRATCH/tmp/l5_t20/<rev>   # frozen source: git archive <rev> src | tar -x -C $SNAP
#   sbatch --partition=<p> --job-name=l5t20_N<N> --export=ALL,SNAP=$SNAP scripts/slurm/l5_t20_mesh.sbatch <N> [--bd]
# Runs tools/l7r_run.py (tools/l7a_run.py: rated K+K_G+K_SP at 7.56 rpm, gravity off, production BEM loads, tilt -6 /
# precone -4, skin wall-length weights, min-norm and wall-flow realisations; shell and coupling mesh at N) on the frozen
# snapshot. --ntasks=8: N30 at --ntasks=1 is OOM-killed (SLURM 11758339/11763868); measured N20 ~15 min per variant
# with --bd (logs/l3v2/p7r74). Base variant only (production GJ route).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${SNAP:?set SNAP to a frozen src snapshot (see usage)}"
export TMPDIR=$SCRATCH/tmp/l5_t20/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
# git archive copies the tracked src/_aeroelast shim but not its untracked compiled .so, so the shim would shadow
# the venv package and fail with "No module named '_aeroelast._aeroelast'" (SLURM 11771315-18): drop the shim.
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1; then rm -rf "$SNAP/src/_aeroelast"; fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
# BeamDyn key points of the official deck (tracked copy; $SCRATCH/ofruns is gone).
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
N=$1; shift
extra=${*:-}
out=logs/l5_oneway/t20/N$N
mkdir -p "$out"
echo "job ${SLURM_JOB_ID:-login} N=$N extra='$extra' snapshot $SNAP start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast, sys; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l7r_run.py "$N" base "$out/t20_N${N}_base.json" $extra 2>&1 \
  | grep -v "^\s*$" | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  | tail -n 60
echo "end $(date -Is)"
