#!/bin/bash
# L5 T100 job 2 (README hashed BEFORE job 1; the prism arrays of job 1): the prism sweeps T-a, one process per variant.
#   sbatch --partition=sequana_cpu_dev --ntasks=14 --time=00:19:00 --job-name=t100_j2 scripts/slurm/l5_t100_job2.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=14
#SBATCH --output=logs/l5_twoway/t100/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t100 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T100 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t100/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20 V2_BLADE_CACHE_DIR=$SCRATCH/l5_twoway/t100/cache
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t100
echo "job ${SLURM_JOB_ID:-login} T100 job 2 start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); core sha $(sha256sum tools/l5tw_t100_core.py | cut -c1-16)"
run() { # tag eta n inset variant
  tag=$1
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -u tools/l5tw_t100_prism.py sweep --arrays $W/arrays_e${2}_n$3.npz --eta $4 --inset $5 --variant $6 --out logs/l5_twoway/t100/sweep_$tag.json 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"
}
run e050_n14_P_free 050 14 0.5 P free &
run e050_n20_P_free 050 20 0.5 P free &
run e050_n20_P_rigid 050 20 0.5 P rigid &
run e050_n20_P_web 050 20 0.5 P web &
run e050_n20_Q_free 050 20 0.5 Q free &
run e040_n20_P_free 040 20 0.4 P free &
run e040_n20_P_rigid 040 20 0.4 P rigid &
wait
echo "end $(date -Is)"
