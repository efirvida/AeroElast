#!/bin/bash
# L5 T120 (logs/l5_twoway/t120/README.md, hashed BEFORE this job): rebuild the production participant of the seven T119 meshes and export its ring node lists; no shell assembly, no structural solve.
#   sbatch scripts/slurm/l5_t120.sbatch
#SBATCH --partition=sequana_cpu_dev
#SBATCH --ntasks=8
#SBATCH --time=00:20:00
#SBATCH --job-name=t120_rings
#SBATCH --output=logs/l5_twoway/t120/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t120 && sha256sum -c preset_sha256.txt) || exit 3
export TMPDIR=$SCRATCH/tmp/t120/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OUT=logs/l5_twoway/t120/rings; mkdir -p "$OUT"
echo "job ${SLURM_JOB_ID:-login} T120 rings start $(date -Is); tree $(git rev-parse --short HEAD); tool $(sha256sum tools/l5tw_t120.py | cut -c1-16)"
MESHES=${MESHES:-"N15_S30 N20_S15 N20_S20 N20_S25 N20_S30 N30_S30 N40_S30"}
for m in $MESHES; do
  ( scripts/aeroenv.sh env PYTHONPATH="$PWD" python -u tools/l5tw_t120.py rings --mesh "$m" --out-dir "$OUT" > "$OUT/log_$m.txt" 2>&1; echo $? > "$TMPDIR/rc_$m"; tail -1 "$OUT/log_$m.txt" ) &
done
wait
bad=0
for m in $MESHES; do [ "$(cat "$TMPDIR/rc_$m" 2>/dev/null || echo 99)" = 0 ] && [ -s "$OUT/rings_$m.npz" ] || { echo "FAILED: $m"; bad=1; }; done
echo "end $(date -Is) failed=$bad"
exit $bad
