#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t60/%x-%j.out
# L5 T60 (README Parts 2, 4, 5): linear buckling of our shell under the rated centrifugal pre-stress on one mesh, lobes, K_G work per stress component, stack of the TE panel (tools/l5tw_t60_modes.py).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t60_modes_n20 --export=ALL,TAG=n20,N=20,Q2A=1 scripts/slurm/l5_t60_modes.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t60 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${TAG:?TAG}" "${N:?N}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
BASE=${BASE:-$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml}
export TMPDIR=$SCRATCH/tmp/l5_t60/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} modes T60 TAG=$TAG N=$N snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t60_modes.py ${STAGE:-run} --tag "$TAG" --chord-divisions "$N" --base-case "$BASE" --snap "$SNAP" ${Q2A:+--q2a} ${FLOOR:+--web-floor $FLOOR} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
# the exit status is the Python stage's (PIPESTATUS[0]), not the filter greps' (grep exits 1 when it keeps no line): a crashed stage must not leave the job COMPLETED 0:0
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
