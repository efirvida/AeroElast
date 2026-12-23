#!/bin/bash
# L5 T112 J2 (logs/l5_twoway/t112/README.md + README_addendum1.md, both hashed BEFORE this job): the shell blade under the stored production field of its own run, one process per entry of JOBS = "<N>:<op>:<omp threads>"
# (op K = K only, the aero load alone; Keff = K + K_G + K_SP with the centrifugal load, the control G-ctl, N20 only), box_skin read (tools/l5tw_t112.py shell).  One allocation for all of them because only one of
# the user's job slots is free (AssocMaxSubmitJobLimit).
# PRISMS = "<N>:<eta>" entries (one single-thread prism process each): the amended station 0.76 (README addendum 2).
#   sbatch --partition=sequana_cpu_bigmem --ntasks=23 --time=02:00:00 --job-name=t112_shell --export=ALL,JOBS="20:K:4:run 20:Keff:4:run 20:K:4:t14 30:K:8:t14",PRISMS="14:0.76 20:0.76 30:0.76" scripts/slurm/l5_t112_shell.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=23
#SBATCH --output=logs/l5_twoway/t112/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t112 && sha256sum -c preset_sha256.txt addendum1_sha256.txt addendum2_sha256.txt) || { echo "T112 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
: "${JOBS:?set JOBS}"
export TMPDIR=$SCRATCH/tmp/t112/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t112"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T112 shell [$JOBS] start $(date -Is); tree $(git rev-parse --short HEAD); tool sha $(sha256sum tools/l5tw_t112.py | cut -c1-16); means N20 $(sha256sum logs/l5_twoway/t64/long/means.npz | cut -c1-16) N30 $(sha256sum logs/l5_twoway/t69/long/means.npz | cut -c1-16)"
for j in $JOBS; do
  IFS=: read -r N op omp kind <<< "$j"
  sfx=$([ "$kind" = t14 ] && echo _t14 || echo "")
  (
    export V2_BLADE_CHORD_DIVISIONS=$N
    echo "[N$N $op $kind] env: $(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')"
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u tools/l5tw_t112.py shell --n "$N" --op "$op" --kind "$kind" --out logs/l5_twoway/t112/shell_N${N}_${op}${sfx}.json 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[N$N $op $kind] /"
    echo "[N$N $op $kind] rc ${PIPESTATUS[0]}"
  ) &
done
mkdir -p logs/l5_twoway/t112/prism
for j in ${PRISMS:-}; do
  IFS=: read -r N e <<< "$j"
  tag=$(awk -v e="$e" 'BEGIN{printf "%03d", e*100+0.5}')
  (
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 V2_BLADE_CHORD_DIVISIONS=$N python -u tools/l5tw_t112.py prism-one --eta "$e" --n "$N" --out logs/l5_twoway/t112/prism/N${N}_e${tag}.json 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[prism N$N e$tag] /"
    echo "[prism N$N e$tag] rc ${PIPESTATUS[0]}"
  ) &
done
wait
echo "end $(date -Is)"
