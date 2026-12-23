#!/bin/bash
# L5 T112 J1 (logs/l5_twoway/t112/README.md + README_addendum1.md, both hashed BEFORE this job): the shell's own free prisms (c_sc, h_sc, GJ) at eta 0.25 - 0.80 step 0.05, 0.90, 0.95 for N = 14, 20, 30:
# 42 independent processes (tools/l5tw_t112.py prism-one), PRISM_PAR at a time; a station whose output already exists is skipped, so a re-run finishes an interrupted job.
#   sbatch --partition=sequana_cpu_dev --ntasks=28 --time=00:19:00 --job-name=t112_prism scripts/slurm/l5_t112_prism.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=28
#SBATCH --output=logs/l5_twoway/t112/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t112 && sha256sum -c preset_sha256.txt addendum1_sha256.txt addendum2_sha256.txt) || { echo "T112 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t112/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t112" logs/l5_twoway/t112/prism
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
export PRISM_PAR=${PRISM_PAR:-${SLURM_NTASKS:-28}}
echo "job ${SLURM_JOB_ID:-login} T112 prisms start $(date -Is); tree $(git rev-parse --short HEAD); tool sha $(sha256sum tools/l5tw_t112.py | cut -c1-16); par $PRISM_PAR"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
task() { # n eta
  n=$1; e=$2
  tag=$(awk -v e="$e" 'BEGIN{printf "%03d", e*100+0.5}')
  out=logs/l5_twoway/t112/prism/N${n}_e${tag}.json
  [ -s "$out" ] && { echo "[N$n e$tag] exists, skipped"; return 0; }
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 V2_BLADE_CHORD_DIVISIONS=$n python -u tools/l5tw_t112.py prism-one --eta "$e" --n "$n" --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics' | sed "s/^/[N$n e$tag] /"
  echo "[N$n e$tag] rc ${PIPESTATUS[0]}"
}
export -f task
for n in 30 20 14; do for e in 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.76 0.80 0.90 0.95; do echo "$n $e"; done; done | xargs -P "$PRISM_PAR" -L1 bash -c 'task $0 $1'
echo "end $(date -Is)"
