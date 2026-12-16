#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=08:00:00
#SBATCH --output=logs/l5_twoway/t56/%x-%j.out
# L5 T56 Part B (README B): the total-Lagrangian static march of the rotating N20 blade under the frozen T51 loads (tools/l5tw_t56_nl.py).
# usage (repo root): sbatch --partition=sequana_cpu --ntasks=8 --time=08:00:00 --job-name=t56_nl_o  --export=ALL,LOADS=o,LABEL=o  scripts/slurm/l5_t56_nl.sbatch
#                    sbatch --partition=sequana_cpu --ntasks=8 --time=08:00:00 --job-name=t56_nl_oc --export=ALL,LOADS=oc,LABEL=oc scripts/slurm/l5_t56_nl.sbatch
# optional TARGETS="0.01 0.02 ..." (load scales), NEWTON=full|ls, MAXIT=<n>, CACHE_U0=<npy> (the centrifugal state of a previous job); LABEL names the outputs (logs/l5_twoway/t56/nl/nl_<label>.json).  TMPDIR and the state files are per-job directories under $SCRATCH/tmp/l5_t56, never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${LOADS:?o|oc}" "${LABEL:?label}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
export TMPDIR=$SCRATCH/tmp/l5_t56/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=${SLURM_NTASKS:-8} OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} nl LOADS=$LOADS LABEL=$LABEL snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t56_nl.py march --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --like logs/l5_twoway/t51/means.npz --snap "$SNAP" \
  --loads "$LOADS" --label "$LABEL" --workdir "$TMPDIR/states" ${TARGETS:+--targets $TARGETS} ${NEWTON:+--newton $NEWTON} ${MAXIT:+--max-it $MAXIT} ${CACHE_U0:+--cache-u0 $CACHE_U0} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "end $(date -Is)"
