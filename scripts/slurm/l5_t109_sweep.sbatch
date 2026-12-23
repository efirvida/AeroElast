#!/bin/bash
# L5 T109 (logs/l5_twoway/t109/README.md + README_addendum*.md, hashed BEFORE this job): the pure-moment sweep on T101b's rigid-ring operator against BeamDyn with K36 = K46 = K56 = 0.
# One job, five processes in parallel (one factorisation each): BeamDyn (the plan of tools/l5tw_t109.py, 30 runs) and the shell K_eff / K at z_L = 108 and 113 m (moments Mx, My and T101b's force sweep for the reproduction control).
#   sbatch --wait --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t109_sweep scripts/slurm/l5_t109_sweep.sbatch
# BeamDyn cases under $SCRATCH/l5_twoway/t109/bd (outside the repository); products logs/l5_twoway/t109/tb/*.json; job log logs/l5_twoway/t109/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t109/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t109 && sha256sum -c preset_sha256.txt && for f in addendum*_sha256.txt; do [ -e "$f" ] && sha256sum -c "$f"; done; true) || { echo "T109 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
(cd logs/l5_twoway/t101 && sha256sum -c preset_b_sha256.txt && for f in b_addendum*_sha256.txt; do [ -e "$f" ] && sha256sum -c "$f"; done; true) || { echo "T101b pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t109/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t109" logs/l5_twoway/t109/tb
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T109 sweep start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); tool $(sha256sum tools/l5tw_t109.py | cut -c1-16)"
run() { # tag, args...
  t=$1; shift
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -u tools/l5tw_t109.py "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$t] /"
  echo "[$t] rc ${PIPESTATUS[0]}"
}
run bd bd --work "$SCRATCH/l5_twoway/t109/bd" --out logs/l5_twoway/t109/tb/bd.json &
for z in 108 113; do
  run Keff_$z shell --op Keff --z-load $z --out logs/l5_twoway/t109/tb/shell_Keff_all_z$z.json &
  run K_$z shell --op K --z-load $z --out logs/l5_twoway/t109/tb/shell_K_all_z$z.json &
done
wait
echo "end $(date -Is)"
