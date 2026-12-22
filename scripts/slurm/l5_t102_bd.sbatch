#!/bin/bash
# L5 T102 stage 2 (logs/l5_twoway/t102/README_addendum1.md, hashed BEFORE this job): BeamDyn standalone, 0R blade, with / without rotation, reference-line variants (tools/l5tw_t102_bd.py).
#   sbatch --partition=sequana_cpu_dev --ntasks=12 --time=00:19:00 --job-name=t102_bd scripts/slurm/l5_t102_bd.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --output=logs/l5_twoway/t102/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t102 && sha256sum -c preset_sha256.txt addendum1_sha256.txt) || { echo "README / addendum 1 of T102 do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t102/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t102"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t102
R0=logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat
T5F=$SCRATCH/l5_twoway/t5f/n20_means.npz
T64=logs/l5_twoway/t64/long/means.npz
echo "job ${SLURM_JOB_ID:-login} T102 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD) (+ uncommitted tools); 0R $(sha256sum $R0 | cut -c1-16) t5f $(sha256sum $T5F | cut -c1-16) t64 $(sha256sum $T64 | cut -c1-16); bd tool $(sha256sum tools/l5tw_t102_bd.py | cut -c1-16)"
run() { # tag cmd...
  tag=$1; shift
  scripts/aeroenv.sh python -u tools/l5tw_t102_bd.py "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"
}
tip() { # config rpm
  run "$1_$2" tips --config "$1" --omega-rpm "$2" --scales 1.0 0.1 --blade "$R0" --work "$W/$1_$2" --out "logs/l5_twoway/t102/bd_$1_$2.json"
}
tip real 7.56 &
tip real 0 &
tip straight 7.56 &
tip straight 0 &
tip untwisted 7.56 &
tip untwisted 0 &
tip both 7.56 &
tip both 0 &
tip nocone 7.56 &
run states_static_t5f states --omega-rpm 0 --means "$T5F" --blade "$R0" --work "$W/states_static_t5f" --out logs/l5_twoway/t102/states_static_t5f.json &
run states_static_t64 states --omega-rpm 0 --means "$T64" --blade "$R0" --work "$W/states_static_t64" --out logs/l5_twoway/t102/states_static_t64.json &
run states_rot_t5f states --omega-rpm 7.56 --means "$T5F" --blade "$R0" --work "$W/states_rot_t5f" --out logs/l5_twoway/t102/states_rot_t5f.json &
wait
echo "end $(date -Is)"
