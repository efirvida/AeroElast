#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=16
#SBATCH --time=01:55:00
#SBATCH --output=logs/l5_twoway/t60/%x-%j.out
# L5 T60 Q1a (README Part 2): CalculiX S8R linear buckling under the rated centrifugal pre-stress on one mesh, every mode classified (tools/l5tw_t60_ccx.py).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu --ntasks=16 --time=01:55:00 --job-name=t60_ccx_n15 --export=ALL,TAG=n15,N=15 scripts/slurm/l5_t60_ccx.sbatch
#   sbatch --partition=sequana_cpu_dev --ntasks=1 --time=00:19:00 --job-name=t60_ccx_n20r --export=ALL,TAG=n20,N=20,REUSE=1,WORK=$SCRATCH/tmp/l5_t40/ccx_n20 scripts/slurm/l5_t60_ccx.sbatch   # modes of the stored T40 N20 run
# TMPDIR and the ccx work directory are per-job directories under $SCRATCH/tmp/l5_t60 and are never cleaned here.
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
C=$(taskset -cp $$ | sed 's/.*: //' | tr ',' '\n' | awk -F- 'NF==2{n+=$2-$1+1} NF==1{n+=1} END{print n}')
echo "job ${SLURM_JOB_ID:-login} host $(hostname) cpus_here=$C nodes=${SLURM_JOB_NODELIST:-?} ntasks=${SLURM_NTASKS:-?}"
# the T56 lesson: ccx S8R at N20 was OOM-killed with 4 CPUs (31 GB) on the batch node; a new ccx run stops here unless the node holds >= 12 CPUs
if [ -z "${REUSE:-}" ] && [ "$C" -lt 12 ]; then echo "only $C CPUs on the batch node: stopping before any work"; exit 3; fi
WORK=${WORK:-$SCRATCH/tmp/l5_t60/ccx_${TAG}_${SLURM_JOB_ID:-login$$}}
echo "job ${SLURM_JOB_ID:-login} ccx T60 TAG=$TAG N=$N workdir $WORK snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t60_ccx.py run --tag "$TAG" --chord-divisions "$N" --base-case "$BASE" --snap "$SNAP" --workdir "$WORK" --threads "$C" ${REUSE:+--reuse} ${FLOOR:+--web-floor $FLOOR} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
# the exit status is the Python stage's (PIPESTATUS[0]), not the filter greps' (grep exits 1 when it keeps no line): a crashed stage must not leave the job COMPLETED 0:0
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
