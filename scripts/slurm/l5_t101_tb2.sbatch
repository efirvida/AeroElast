#!/bin/bash
# L5 T101b job 2 (logs/l5_twoway/t101/README_b.md + README_b_addendum*.md, hashed BEFORE this job).
# Job 2 = the outboard measurement (submitted only after job 1's controls are read): the shell at z_L = 108 and 113 m with {K ALL, K_eff ALL}, one factorisation per process, in parallel.
#   sbatch --wait --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t101b_out scripts/slurm/l5_t101_tb2.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t101/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t101 && sha256sum -c preset_b_sha256.txt && for f in b_addendum*_sha256.txt; do [ -e "$f" ] && sha256sum -c "$f"; done; true) || { echo "T101b pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t101b/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" logs/l5_twoway/t101/tb
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T101b outboard start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); tool $(sha256sum tools/l5tw_t101_tb.py | cut -c1-16)"
run() { # tag, args...
  t=$1; shift
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -u tools/l5tw_t101_tb.py "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$t] /"
  echo "[$t] rc ${PIPESTATUS[0]}"
}
for z in 108 113; do
  run Keff_$z shell --op Keff --constraint all --z-load $z --out logs/l5_twoway/t101/tb/shell_Keff_all_z$z.json &
  run K_$z shell --op K --constraint all --z-load $z --out logs/l5_twoway/t101/tb/shell_K_all_z$z.json &
done
wait
echo "end $(date -Is)"
