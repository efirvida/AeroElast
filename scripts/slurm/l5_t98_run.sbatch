#!/bin/bash
# L5 T98 (logs/l5_twoway/t98/README.md + README_addendum1.md, both hashed BEFORE this job): the N20 shell free (A_t14, A) and with every station ring rigid in its plane (B_all, B_1m, B_4m),
# plus the two unchanged-tool BeamDyn tip-load runs on the 0R table (full, and K16 = K26 = 0).  Seven processes in parallel inside one allocation.
#   sbatch --partition=sequana_cpu_dev --ntasks=12 --time=00:19:00 --job-name=t98_run scripts/slurm/l5_t98_run.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --output=logs/l5_twoway/t98/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t98 && sha256sum -c preset_sha256.txt addendum1_sha256.txt blade_noK_sha256.txt) || { echo "T98 pre-set / addendum / blade file do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t98/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t98"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t98
R0=logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat
R0K=logs/l5_twoway/t98/blade_r0_noK1626.dat
T64=logs/l5_twoway/t64/long/means.npz
echo "job ${SLURM_JOB_ID:-login} T98 start $(date -Is); tree $(git rev-parse --short HEAD); env V2_BLADE_MESHER=$V2_BLADE_MESHER V2_BLADE_CHORD_DIVISIONS=$V2_BLADE_CHORD_DIVISIONS; 0R $(sha256sum $R0 | cut -c1-16) 0R-noK $(sha256sum $R0K | cut -c1-16) t64 $(sha256sum $T64 | cut -c1-16) t5f $(sha256sum $SCRATCH/l5_twoway/t5f/n20_means.npz | cut -c1-16)"
shell() { # config [extra args]
  c=$1; shift
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python -u tools/l5tw_t98_run.py shell --config "$c" --out logs/l5_twoway/t98/shell_$c.json "$@" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$c] /"
  echo "[$c] rc ${PIPESTATUS[0]}"
}
bd() { # tag table
  scripts/aeroenv.sh env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t14_run.py --bd-only --means "$T64" --sonata "$2" --work "$W/$1" --out logs/l5_twoway/t98/bd_$1.json 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$1] /"
  echo "[$1] rc ${PIPESTATUS[0]}"
}
shell A_t14 --g1 &
shell A &
shell B_all &
shell B_1m &
shell B_4m &
bd r0_tip "$R0" &
bd r0nok_tip "$R0K" &
wait
echo "end $(date -Is)"
