#!/bin/bash
# L5 T106 job B (README.md section 4 + README_addendum1.md + README_addendum2.md, hashed BEFORE this job): BeamDyn on the 0R blade with the tilt correction of each variant:
# the T84 run (t64 / t51 fields, lin + nl, rotating) and the T14 states (T5f means), tools unchanged.
#   sbatch --partition=sequana_cpu_dev --ntasks=14 --time=00:19:00 --job-name=t106_B scripts/slurm/l5_t106_jobB.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=14
#SBATCH --output=logs/l5_twoway/t106/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t106 && sha256sum -c preset_sha256.txt addendum1_sha256.txt addendum2_sha256.txt) || { echo "T106 pre-set / addenda do not match their hashes: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t106/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t106"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
W=$SCRATCH/l5_twoway/t106
O=logs/l5_twoway/t106
T5F=$SCRATCH/l5_twoway/t5f/n20_means.npz
echo "job ${SLURM_JOB_ID:-login} T106 job B start $(date -Is); table tool $(sha256sum tools/l5tw_t106_blade.py | cut -c1-16) 0R $(sha256sum logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat | cut -c1-16) t5f $(sha256sum $T5F | cut -c1-16)"
run() { tag=$1; shift
  scripts/aeroenv.sh python -u "$@" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$tag] /"
  echo "[$tag] rc ${PIPESTATUS[0]}"; }
for v in B1 B2a B2b B2c B2h B3 Btau; do
  tb=$O/tables/blade_$v.dat
  scripts/aeroenv.sh python tools/l5tw_t106_blade.py table --variant $v --out $tb 2>&1 | grep -v -i "$FILT" | grep -v "^\s*$"
  echo "$v table $(sha256sum $tb | cut -c1-16)"
  run bd_$v tools/l5tw_t84_bd.py run --blade $tb --work $W/bd_$v --out $O/bd_$v.json &
  run st_$v tools/l5tw_t14_run.py --bd-only --no-tip --means $T5F --sonata $tb --work $W/st_$v --out $O/states_${v}_t5f.json &
done
wait
echo "end $(date -Is)"
