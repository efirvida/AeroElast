#!/bin/bash
# T21 (odd/tasks/l5-two-way.md T21, S9): K_G(u) rebuild diagnosis on the T18 r1 run, N15. tools/diag_kg_rebuild.py (read-only on the run directory).
# usage: sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t21_<tag> \
#   --export=ALL,SNAP=$SCRATCH/tmp/l5_t17/snap,TAG=<tag>,STATES=<ubar:13.91+raw:12+...> (+ separates, commas break --export)[,RUN=<run dir>][,EXTRA=--no-eigs] scripts/slurm/l5_t21_diag.sbatch
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t21/diag-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd $REPO
: "${SNAP:?}" "${TAG:?}" "${STATES:?}"
: "${RUN:=$SCRATCH/l5_twoway/t18/r1-11777903}" "${EXTRA:=}"
V=$SCRATCH/tmp/l5_t21/diag_${TAG}
mkdir -p $V/case && cp $REPO/logs/l5_twoway/t18/case_N15/solid.yaml $V/case/solid.yaml
export TMPDIR=$SCRATCH/tmp/l5_t21/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
ulimit -n 65535 >/dev/null 2>&1 || true
echo "job ${SLURM_JOB_ID:-login} tag=$TAG states=$STATES run=$RUN snapshot=$SNAP ($(head -c 120 $SNAP/COMMIT)) start $(date -Is)"
cd $V
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
$REPO/scripts/aeroenv.sh python -u $REPO/tools/diag_kg_rebuild.py case/solid.yaml $V/work $RUN $REPO/logs/l5_twoway/t21/diag_${TAG}.json --states "${STATES//+/,}" $EXTRA 2>&1 | grep --line-buffered -v -i "$FILTER"
echo "end $(date -Is)"
