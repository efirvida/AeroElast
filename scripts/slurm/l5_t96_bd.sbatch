#!/bin/bash
# L5 T96 stage 2 (logs/l5_twoway/t96/README_addendum1.md, hashed BEFORE this job): BeamDyn-only T14 stage, UNCHANGED tool, four invocations in parallel.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t96_bd scripts/slurm/l5_t96_bd.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t96/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t96 && sha256sum -c preset_sha256.txt) || { echo "README of T96 does not match its hash: refusing to run"; exit 3; }
(cd logs/l5_twoway/t96 && sha256sum -c addendum1_sha256.txt) || { echo "addendum 1 does not match its hash: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t96/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t96"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t96
S2=logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat
R0=logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat
T5F=$SCRATCH/l5_twoway/t5f/n20_means.npz
T64=logs/l5_twoway/t64/long/means.npz
echo "job ${SLURM_JOB_ID:-login} T96 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD); s2 $(sha256sum $S2 | cut -c1-16) 0R $(sha256sum $R0 | cut -c1-16) t5f $(sha256sum $T5F | cut -c1-16) t64 $(sha256sum $T64 | cut -c1-16)"
run() { # tag blade means
  scripts/aeroenv.sh python -u tools/l5tw_t14_run.py --bd-only --no-tip --means "$3" --sonata "$2" --work "$W/$1" --out logs/l5_twoway/t96/bd_$1.json 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$1] /"
  echo "[$1] rc ${PIPESTATUS[0]}"
}
run s2_t5f "$S2" "$T5F" &
run r0_t5f "$R0" "$T5F" &
run r0_t64 "$R0" "$T64" &
run s2_t64 "$S2" "$T64" &
wait
echo "end $(date -Is)"
