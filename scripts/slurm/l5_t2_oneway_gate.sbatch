#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=02:00:00
#SBATCH --output=logs/l5_twoway/t2/t2-%x-%j.out
# L5 two-way T2 (odd/tasks/l5-two-way.md S2 S6): the one-way gate, shell N20 vs BeamDyn (official deck and SONATA blade) under the same
# production rated loads. One job: tools/l5tw_t2_run.py = tools/l7r_run.py <N> base --bd plus the SONATA BeamDyn run on the same loads.
# usage (repo root, after `mkdir -p logs/l5_twoway/t2`):
#   sbatch --partition=sequana_cpu --job-name=l5t2 scripts/slurm/l5_t2_oneway_gate.sbatch [N]
# Frozen source: the T20 snapshot (git archive b43aa73a src), so the shell numbers are those of logs/l5_oneway/t20/N20.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${1:-20}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t20/b43aa73a}
export TMPDIR=$SCRATCH/tmp/l5_t2/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
out=logs/l5_twoway/t2/run
mkdir -p "$out"
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot $SNAP start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t2_run.py "$N" "$out/t2_N${N}_base.json" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat 2>&1 \
  | grep -v "^\s*$" | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  | tail -n 80
echo "end $(date -Is)"
