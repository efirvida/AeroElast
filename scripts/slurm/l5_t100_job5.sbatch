#!/bin/bash
# L5 T100 job 5 (logs/l5_twoway/t100/README_addendum4.md, hashed BEFORE this job): T-b with K + K_G and with K + K_SP at three loaded stations.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t100_j5 scripts/slurm/l5_t100_job5.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t100/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t100 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T100 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t100/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T100 job 5 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools)"
run() { tag=$1; shift
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -u "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"; }
run blade_KG tools/l5tw_t100_blade.py --op KG --load-z 78 85 100 --no-v1 --out logs/l5_twoway/t100/blade_KG3.json &
run blade_KSP tools/l5tw_t100_blade.py --op KSP --load-z 78 85 100 --no-v1 --out logs/l5_twoway/t100/blade_KSP3.json &
wait
echo "end $(date -Is)"
