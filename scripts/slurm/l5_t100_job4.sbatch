#!/bin/bash
# L5 T100 job 4 (logs/l5_twoway/t100/README_addendum3.md, hashed BEFORE this job): the lever sweeps of the taper2 / twist / both prisms at eta 0.5.
#   sbatch --partition=sequana_cpu_dev --ntasks=6 --time=00:19:00 --job-name=t100_j4 scripts/slurm/l5_t100_job4.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=6
#SBATCH --output=logs/l5_twoway/t100/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t100 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T100 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t100/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20 V2_BLADE_CACHE_DIR=$SCRATCH/l5_twoway/t100/cache
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t100
echo "job ${SLURM_JOB_ID:-login} T100 job 4 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); core sha $(sha256sum tools/l5tw_t100_core.py | cut -c1-16)"
run() { # tag omp cmd...
  tag=$1; omp=$2; shift 2
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u "$@" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"
}
for v in taper2 twist both; do
  ( run arr_$v 1 tools/l5tw_t100_prism.py arrays --eta 0.5 --n 20 --source-variant $v --out $W/arrays_e050_n20_$v.npz && \
    run lever_$v 2 tools/l5tw_t100_prism.py sweep --arrays $W/arrays_e050_n20_$v.npz --eta 0.5 --inset P --variant free --source-variant $v --lever --out logs/l5_twoway/t100/lever_e050_n20_$v.json ) &
done
wait
echo "end $(date -Is)"
