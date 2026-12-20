#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t85/%x-%j.out
# L5 T85 (README 4): buckling factors and the smooth-traction panel response of the blade (ETA_LO=0) or of an outboard patch (ETA_LO>0, the mesher's eta_bounds) at chord_divisions N (tools/l5tw_t85_panel.py patch).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t85_p20 --export=ALL,TAG=p20,N=20,ETA_LO=0.72 scripts/slurm/l5_t85_patch.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t85 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${TAG:?TAG}" "${N:?N}" "${ETA_LO:?ETA_LO}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
BASE=${BASE:-$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml}
export TMPDIR=$SCRATCH/tmp/l5_t85/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T85 TAG=$TAG N=$N ETA_LO=$ETA_LO snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t85_panel.py patch --tag "$TAG" --n "$N" --eta-lo "$ETA_LO" --base-case "$BASE" --snap "$SNAP" ${NEV:+--nev $NEV} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
