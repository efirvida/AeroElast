#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=24
#SBATCH --time=02:30:00
#SBATCH --output=logs/l5_twoway/t56/%x-%j.out
# L5 T56 A3 (README A.6): CalculiX S8R on the N20 mesh of the T51 run under the T51 stored nodal loads, parked linear (P) and rotating perturbation (R).
# usage (repo root): sbatch --partition=sequana_cpu --ntasks=24 --time=02:30:00 --job-name=t56_ccx scripts/slurm/l5_t56_ccx.sbatch
# TMPDIR and the ccx work directory are per-job directories under $SCRATCH/tmp/l5_t56 and are never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
export TMPDIR=$SCRATCH/tmp/l5_t56/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
# the first attempt (11788458, 16 tasks over 4 nodes) was OOM-killed: the batch step held 4 CPUs = 31 GB on its node and ccx S8R at N20 needs more; this script stops before any work unless the batch node holds >= 12 CPUs (T10 precedent)
C=$(taskset -cp $$ | sed 's/.*: //' | tr ',' '\n' | awk -F- 'NF==2{n+=$2-$1+1} NF==1{n+=1} END{print n}')
echo "job ${SLURM_JOB_ID:-login} host $(hostname) cpus_here=$C nodes=${SLURM_JOB_NODELIST:-?} ntasks=${SLURM_NTASKS:-?}"
if [ "$C" -lt 12 ]; then echo "only $C CPUs on the batch node: stopping before any work"; exit 3; fi
echo "job ${SLURM_JOB_ID:-login} ccx T56 snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t56_ccx.py --run $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --like logs/l5_twoway/t51/means.npz --snap "$SNAP" \
  --workdir "$SCRATCH/tmp/l5_t56/ccx_${SLURM_JOB_ID:-login$$}" --threads "$C" ${CASES:+--cases $CASES} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "end $(date -Is)"
