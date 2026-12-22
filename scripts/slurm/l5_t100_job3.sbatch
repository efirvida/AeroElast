#!/bin/bash
# L5 T100 job 3 (logs/l5_twoway/t100/README_addendum2.md, hashed BEFORE this job): blade T-b at four loaded stations (K and K_eff), the eta 0.6 prism, and the lever sweeps of the untapered and the tapered prism.
#   sbatch --partition=sequana_cpu_dev --ntasks=12 --time=00:19:00 --job-name=t100_j3 scripts/slurm/l5_t100_job3.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --output=logs/l5_twoway/t100/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t100 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T100 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t100/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20 V2_BLADE_CACHE_DIR=$SCRATCH/l5_twoway/t100/cache
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t100
echo "job ${SLURM_JOB_ID:-login} T100 job 3 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); core sha $(sha256sum tools/l5tw_t100_core.py | cut -c1-16)"
run() { # tag omp cmd...
  tag=$1; omp=$2; shift 2
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u "$@" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"
}
run blade_K3 2 tools/l5tw_t100_blade.py --op K --load-z 72 78 85 100 --no-v1 --out logs/l5_twoway/t100/blade_K3.json &
run blade_Keff3 2 tools/l5tw_t100_blade.py --op Keff --load-z 72 78 85 100 --no-v1 --out logs/l5_twoway/t100/blade_Keff3.json &
( run arr_e060_n20 1 tools/l5tw_t100_prism.py arrays --eta 0.6 --n 20 --out $W/arrays_e060_n20.npz && \
  run e060_n20_P_free 2 tools/l5tw_t100_prism.py sweep --arrays $W/arrays_e060_n20.npz --eta 0.6 --inset P --variant free --out logs/l5_twoway/t100/sweep_e060_n20_P_free.json ) &
( run arr_e050_n20_taper 1 tools/l5tw_t100_prism.py arrays --eta 0.5 --n 20 --taper --out $W/arrays_e050_n20_taper.npz && \
  run lever_e050_n20_taper 2 tools/l5tw_t100_prism.py sweep --arrays $W/arrays_e050_n20_taper.npz --eta 0.5 --inset P --variant free --taper --lever --out logs/l5_twoway/t100/lever_e050_n20_taper.json ) &
run lever_e050_n20 2 tools/l5tw_t100_prism.py sweep --arrays $W/arrays_e050_n20.npz --eta 0.5 --inset P --variant free --lever --out logs/l5_twoway/t100/lever_e050_n20.json &
run lever_e050_n20_rigid 2 tools/l5tw_t100_prism.py sweep --arrays $W/arrays_e050_n20.npz --eta 0.5 --inset P --variant rigid --lever --out logs/l5_twoway/t100/lever_e050_n20_rigid.json &
wait
echo "end $(date -Is)"
