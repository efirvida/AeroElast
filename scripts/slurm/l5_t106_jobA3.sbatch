#!/bin/bash
# L5 T106 job A3 (A3 only: the first submission failed on BeamDyn input rule kp_yr(root) = 0, fixed by translating the locus) (logs/l5_twoway/t106/README.md + README_addendum1.md, hashed BEFORE this job): the canonical box in BeamDyn, variants A1 / A2 / A3, twin and tapered.
#   sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=t106_A3 scripts/slurm/l5_t106_jobA3.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --output=logs/l5_twoway/t106/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t106 && sha256sum -c preset_sha256.txt addendum1_sha256.txt) || { echo "T106 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t106/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t106"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t106
O=logs/l5_twoway/t106
echo "job ${SLURM_JOB_ID:-login} T106 job A3 (A3 only: the first submission failed on BeamDyn input rule kp_yr(root) = 0, fixed by translating the locus) start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); bd tool $(sha256sum tools/l5tw_t106_bd.py | cut -c1-16)"
run() { tag=$1; shift
  scripts/aeroenv.sh python -u tools/l5tw_t106_bd.py "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"; }
for v in A3; do for cs in taper twin; do
  run ${v}_${cs} canon --variant $v --case $cs --scales 0.1 1.0 --work $W/${v}_${cs} --out $O/canon_${v}_${cs}.json &
done; done
wait
echo "end $(date -Is)"
