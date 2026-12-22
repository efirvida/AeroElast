#!/bin/bash
# L5 T105 job 1 (logs/l5_twoway/t105/README.md + README_addendum1.md, hashed BEFORE this job): shell A / B / C and solid A / B, twin and tapered.
#   sbatch --partition=sequana_cpu_dev --ntasks=24 --time=00:19:00 --job-name=t105_j1 scripts/slurm/l5_t105_job1.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=24
#SBATCH --output=logs/l5_twoway/t105/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t105 && sha256sum -c preset_sha256.txt addendum1_sha256.txt) || { echo "T105 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t105/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t105"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t105
O=logs/l5_twoway/t105
echo "job ${SLURM_JOB_ID:-login} T105 job 1 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); core $(sha256sum tools/l5tw_t105_core.py | cut -c1-16)"
run() { tag=$1; shift
  scripts/aeroenv.sh python -u tools/l5tw_t105_run.py "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"; }
for lv in A B C; do for cs in taper twin; do
  run shell_${lv}_${cs} shell --level $lv --case $cs --out $O/shell_${lv}_${cs}.json &
done; done
for lv in A B; do for cs in taper twin; do
  run solid_${lv}_${cs} solid --level $lv --case $cs --threads 4 --work $W/solid_${lv}_${cs} --out $O/solid_${lv}_${cs}.json &
done; done
wait
echo "end $(date -Is)"
