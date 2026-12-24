#!/bin/bash
# L5 T121 (logs/l5_twoway/t121/README.md, hashed BEFORE this job): the four gate-REJECTED meshes of T119 as labelled OUT-OF-GATE points, plus the control N20_S30, under T119's common load, static, K and K_eff
# (tools/l5tw_t121.py shell; the gate is bypassed in the tool process only).  One process per entry of JOBS = "<mesh>:<omp threads>".  JOBS, SMOKE and SNAP go through the environment.
#   smoke: SNAP=... SMOKE=1 JOBS="N20_S35:4" sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:20:00 --job-name=t121_smoke scripts/slurm/l5_t121.sbatch
#   solves: SNAP=... sbatch --partition=<sequana_cpu|sequana_cpu_bigmem> --ntasks=28 --time=03:00:00 --job-name=t121_shell scripts/slurm/l5_t121.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=28
#SBATCH --output=logs/l5_twoway/t121/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
JOBS=${JOBS:-"N20_S30:4 N20_S35:4 N20_S40:4 N30_S35:8 N30_S40:8"}
(cd logs/l5_twoway/t121 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T121 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T121 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
OUT=logs/l5_twoway/t121; SM=()
if [ -n "${SMOKE:-}" ]; then OUT=logs/l5_twoway/t121/smoke; SM=(--smoke); fi
export TMPDIR=$SCRATCH/tmp/t121/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$OUT"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T121 [$JOBS] smoke=${SMOKE:-0} start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t121.py | cut -c1-16); preset $(cut -c1-16 logs/l5_twoway/t121/preset_sha256.txt)"
for j in $JOBS; do
  IFS=: read -r mesh omp <<< "$j"
  (
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u tools/l5tw_t121.py shell --mesh "$mesh" --ops K,Keff --out-dir "$OUT" "${SM[@]}" 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$mesh] /"
    rc=${PIPESTATUS[0]}; echo "[$mesh] rc $rc"; echo "$rc" > "$TMPDIR/rc_$mesh"
  ) &
done
wait
bad=0; n=0
for j in $JOBS; do
  IFS=: read -r mesh omp <<< "$j"; n=$((n+1))
  [ "$(cat "$TMPDIR/rc_$mesh" 2>/dev/null || echo 99)" = 0 ] || { echo "FAILED: $mesh"; bad=1; continue; }
  for op in K Keff; do ls "$OUT"/shell_"${mesh}"_*_"${op}".json > /dev/null 2>&1 || { echo "MISSING: $mesh $op"; bad=1; }; done
done
echo "end $(date -Is); failed=$bad of $n"
exit $bad
