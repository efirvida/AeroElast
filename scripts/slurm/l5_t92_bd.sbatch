#!/bin/bash
# L5 T92 (logs/l5_twoway/t92/README.md, hashed BEFORE any job) step 8: BeamDyn standalone on the style-0R blade, the T68 chain unchanged (field t64 = run 11790528 means, 7.56 rpm, root coned 4 deg, q0's discretisation).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t92_bd scripts/slurm/l5_t92_bd.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t92/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
README_SHA=3e74a42d5d319fde4a1afffe3d43f3e5885e0107ad54573a638e3ba0d7d533c6
echo "$README_SHA  logs/l5_twoway/t92/README.md" | sha256sum -c - || { echo "README of T92 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t92/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t92"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
BL=logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat
echo "job ${SLURM_JOB_ID:-login} T92 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD); blade $BL $(sha256sum $BL | cut -c1-16)"
scripts/aeroenv.sh python -u tools/l5tw_t84_bd.py run --blade "$BL" --work "$SCRATCH/l5_twoway/t92/bd_R" --out logs/l5_twoway/t92/bd_R.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
r=${PIPESTATUS[0]}; echo "bd R rc $r"
echo "end $(date -Is)"
exit "$r"
