#!/bin/bash
# L5 T105 job 2 (logs/l5_twoway/t105/README_addendum2.md, hashed BEFORE this job): the coarser level Z of both models, twin and tapered.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t105_j2 scripts/slurm/l5_t105_job2.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t105/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t105 && sha256sum -c preset_sha256.txt addendum1_sha256.txt addendum2_sha256.txt) || { echo "T105 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t105/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t105"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t105
O=logs/l5_twoway/t105
echo "job ${SLURM_JOB_ID:-login} T105 job 2 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools)"
run() { tag=$1; shift
  scripts/aeroenv.sh python -u tools/l5tw_t105_run.py "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"; }
for cs in taper twin; do
  run shell_Z_${cs} shell --level Z --case $cs --out $O/shell_Z_${cs}.json &
  run solid_Z_${cs} solid --level Z --case $cs --threads 2 --work $W/solid_Z_${cs} --out $O/solid_Z_${cs}.json &
done
wait
echo "end $(date -Is)"
