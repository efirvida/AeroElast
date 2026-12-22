#!/bin/bash
# L5 T100 job 1 (logs/l5_twoway/t100/README.md, hashed BEFORE this job): the mesher arrays of the prisms (eta 0.5 N14 / N20, eta 0.4 N20), the verification cases, and the blade T-b sweeps and
# V1 decomposition for both operators (K, K_eff).  Six processes in parallel inside one allocation.
#   sbatch --partition=sequana_cpu_dev --ntasks=12 --time=00:19:00 --job-name=t100_j1 scripts/slurm/l5_t100_job1.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --output=logs/l5_twoway/t100/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t100 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T100 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t100/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t100"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20 V2_BLADE_CACHE_DIR=$SCRATCH/l5_twoway/t100/cache
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t100
echo "job ${SLURM_JOB_ID:-login} T100 job 1 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); core sha $(sha256sum tools/l5tw_t100_core.py | cut -c1-16)"
run() { # tag omp cmd...
  tag=$1; omp=$2; shift 2
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u "$@" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"
}
run arr_e050_n14 1 tools/l5tw_t100_prism.py arrays --eta 0.5 --n 14 --out $W/arrays_e050_n14.npz &
run arr_e050_n20 1 tools/l5tw_t100_prism.py arrays --eta 0.5 --n 20 --out $W/arrays_e050_n20.npz &
run arr_e040_n20 1 tools/l5tw_t100_prism.py arrays --eta 0.4 --n 20 --out $W/arrays_e040_n20.npz &
run verify 2 tools/l5tw_t100_prism.py verify --out logs/l5_twoway/t100/verify.json &
run blade_K 2 tools/l5tw_t100_blade.py --op K --out logs/l5_twoway/t100/blade_K.json &
run blade_Keff 2 tools/l5tw_t100_blade.py --op Keff --out logs/l5_twoway/t100/blade_Keff.json &
wait
echo "end $(date -Is)"
