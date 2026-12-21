#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t89/%x-%j.out
# L5 T89 G2 (logs/l5_twoway/t88/STUDY.md lines 168-171; pre-set logs/l5_twoway/t89/README.md): the T85 patch job (scripts/slurm/l5_t85_patch.sbatch, the same tool stage) with the mesher's span_aspect passed through (tools/l5tw_t85_panel.py patch --span-aspect) and its outputs under logs/l5_twoway/t89/.
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t89_ar135 --export=ALL,TAG=ar135,N=40,ETA_LO=0.72,SPAN_ASPECT=1.35 scripts/slurm/l5_t89_patch.sbatch
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t89 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${TAG:?TAG}" "${N:?N}" "${ETA_LO:?ETA_LO}" "${SPAN_ASPECT:?SPAN_ASPECT}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
BASE=${BASE:-$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml}
export TMPDIR=$SCRATCH/tmp/l5_t89/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T89 TAG=$TAG N=$N ETA_LO=$ETA_LO SPAN_ASPECT=$SPAN_ASPECT snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t85_panel.py patch --tag "$TAG" --n "$N" --eta-lo "$ETA_LO" --span-aspect "$SPAN_ASPECT" --out-dir "$PWD/logs/l5_twoway/t89" --base-case "$BASE" --snap "$SNAP" ${NEV:+--nev $NEV} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
