#!/bin/bash
# T18 N15 gate, spectral part (odd/tasks/l5-two-way.md T18): K + K_G + K_SP of the production rotor operator at the T18 N15 case (web_min_thickness 0.001),
# via logs/l5_twoway/t15/diag/diag_variant.py --variant P (read-only reuse; --no-newmark: eigen-analysis only, negatives of A x = lambda M x, first flap/edge/torsion).
# usage: sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:20:00 --job-name=l5t18_diag --export=ALL,SNAP=$SCRATCH/tmp/l5_t17/snap,CASE=<dir holding solid.yaml (the generated T18 case)>,N=15 scripts/slurm/l5_t18_diag.sbatch
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t18/diag-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd $REPO
: "${SNAP:?}" "${CASE:?}" "${N:?}"
V=$SCRATCH/tmp/l5_t18/diag_N${N}
mkdir -p $V/case && cp $CASE/solid.yaml $V/case/solid.yaml
grep -n "chord_divisions\|web_min_thickness\|tip_cap\|cone_structure" $V/case/solid.yaml
export TMPDIR=$SCRATCH/tmp/l5_t18/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
ulimit -n 65535 >/dev/null 2>&1 || true
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot=$SNAP ($(head -c 120 $SNAP/COMMIT)) start $(date -Is)"
cd $V
# etas of the T17 N20 Rayleigh auto (7.9411e-3, 0.11117; < 0.1 % apart between meshes, they do not enter the eigen-analysis)
$REPO/scripts/aeroenv.sh python $REPO/logs/l5_twoway/t15/diag/diag_variant.py case/solid.yaml $V/work $REPO/logs/l5_twoway/t18/diag_N${N}.json --variant P --eta-k 0.007941045 --eta-m 0.11117012 --v3 --no-newmark 2>&1 | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
