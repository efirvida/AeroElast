#!/bin/bash
# L5 T64 / T67: re-measure of validation-matrix group 35 (tube_projection) on the committed tree.
#   read only : sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t64_m35r --output=logs/l5_twoway/t64/matrix35-%x-%j.out scripts/slurm/l5_t64_matrix35.sbatch
#   with write: the same with --export=ALL,WRITE=1,CHECK_GIT_SNAPSHOT=<dir holding a file `revision`> (only after the read-only run printed the expected moved
#               values; compute nodes have no git, so the revision the store stamps is the one written on the login node: tools/validation_matrix.py head_revision)
#SBATCH --export=ALL
#SBATCH --ntasks=4
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t64/matrix35-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} WRITE=${WRITE:-0} revision ${CHECK_GIT_SNAPSHOT:+$(cat "$CHECK_GIT_SNAPSHOT/revision")} start $(date -Is)"
if [ "${WRITE:-0}" = "1" ]; then W=--write; else W=; fi
scripts/aeroenv.sh python tools/validation_matrix.py regression --group 35 $W 2>&1 | grep -v -i "$F" | tail -n 80
rc=${PIPESTATUS[0]}
echo "regression rc: $rc"
echo "end $(date -Is)"
exit $rc
