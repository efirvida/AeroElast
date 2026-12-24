#!/bin/bash
# L5 T119 J2 (logs/l5_twoway/t119/README.md, hashed BEFORE this job): the seven gate-passing matrix meshes under ONE common load field (T35's strips of the N30 run through each mesh's own production projector), static,
# K and K_eff, base and (on N20_S20 / N30_S30) the web floors F1 / F5; every run stores its displacement field, its backward error and the ring / box_skin strip reads (tools/l5tw_t119.py shell).
# One process per entry of JOBS = "<mesh>:<variants>:<omp threads>".  Tool files are checked against the snapshot named by SNAP, the pre-set against its hash; a failed process fails the job.
#   smoke (no factorisation, the chain only): sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:20:00 --job-name=t119_smoke --export=ALL,SNAP=logs/l5_twoway/t119/snapshot_J2,SMOKE=1,JOBS="N20_S20:base,F1:4" scripts/slurm/l5_t119_shell.sbatch
#   J2: sbatch --partition=<sequana_cpu|sequana_cpu_bigmem> --ntasks=32 --time=03:00:00 --job-name=t119_shell --export=ALL,SNAP=logs/l5_twoway/t119/snapshot_J2 scripts/slurm/l5_t119_shell.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=32
#SBATCH --output=logs/l5_twoway/t119/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
JOBS=${JOBS:-"N15_S30:base:2 N20_S15:base:2 N20_S20:base,F1,F5:4 N20_S25:base:2 N20_S30:base:4 N30_S30:base,F1,F5,ctl:8 N40_S30:base:8"}
(cd logs/l5_twoway/t119 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T119 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T119 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
OUT=logs/l5_twoway/t119; FIELDS=logs/l5_twoway/t119/fields; SM=()
if [ -n "${SMOKE:-}" ]; then OUT=logs/l5_twoway/t119/smoke; FIELDS=logs/l5_twoway/t119/smoke/fields; SM=(--smoke); fi
export TMPDIR=$SCRATCH/tmp/t119/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t119" "$OUT" "$FIELDS"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T119 shell [$JOBS] smoke=${SMOKE:-0} start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t119.py | cut -c1-16); preset $(cut -c1-16 logs/l5_twoway/t119/preset_sha256.txt); strips $(sha256sum logs/l5_twoway/t28/means.npz | cut -c1-16); reference load $(sha256sum logs/l5_twoway/t35/proxy_n30s.npz | cut -c1-16)"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
n_jobs=0
for j in $JOBS; do
  IFS=: read -r mesh variants omp <<< "$j"
  n_jobs=$((n_jobs+1))
  (
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u tools/l5tw_t119.py shell --mesh "$mesh" --variants "$variants" --ops K,Keff --out-dir "$OUT" --fields-dir "$FIELDS" "${SM[@]}" 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$mesh] /"
    rc=${PIPESTATUS[0]}
    echo "[$mesh] rc $rc"
    echo "$rc" > "$TMPDIR/rc_$mesh"
  ) &
done
wait
bad=0
for j in $JOBS; do
  IFS=: read -r mesh variants omp <<< "$j"
  [ "$(cat "$TMPDIR/rc_$mesh" 2>/dev/null || echo 99)" = 0 ] || { echo "FAILED: $mesh"; bad=1; continue; }
  for v in ${variants//,/ }; do for op in K Keff; do [ -s "$OUT/shell_${mesh}_${v}_${op}.json" ] || { echo "MISSING: $mesh $v $op"; bad=1; }; done; done
done
echo "end $(date -Is); failed=$bad of $n_jobs"
exit $bad
