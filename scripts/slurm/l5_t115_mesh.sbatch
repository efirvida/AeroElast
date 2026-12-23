#!/bin/bash
# L5 T115 J1 (logs/l5_twoway/t115/): MESH-ONLY scan (no solve, no c_sc, no h_sc, no GJ), before the pre-set: ring counts of the N40 prism families at the 16 stations, to choose the spanwise
# partner of F30 (N30, c / 30) BEFORE any N40 prism value exists.  One mesh per (aspect, eta): aspect 4/3 (F40x, the nominal c / 30), 1.2 and 1.5 (the alternatives).  Tool bytes checked against SNAP.
#   sbatch --partition=sequana_cpu_dev --ntasks=24 --time=00:19:00 --job-name=t115_mesh --export=ALL,SNAP=logs/l5_twoway/t115/snapshot_J1 scripts/slurm/l5_t115_mesh.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=24
#SBATCH --output=logs/l5_twoway/t115/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T115 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t115/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t113" logs/l5_twoway/t115/mesh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
echo "job ${SLURM_JOB_ID:-login} T115 mesh scan start $(date -Is); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t113.py | cut -c1-16)"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
task() { # aspect eta
  asp=$1; e=$2
  tag=$(awk -v e="$e" 'BEGIN{printf "%03d", e*100+0.5}')
  out=logs/l5_twoway/t115/mesh/F40x_a${asp}_e${tag}.json
  [ -s "$out" ] && { echo "[F40x a$asp e$tag] exists, skipped"; return 0; }
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t113.py mesh-one --family F40x --eta "$e" --aspect "$asp" --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics' | sed "s/^/[F40x a$asp e$tag] /"
  rc=${PIPESTATUS[0]}
  echo "[F40x a$asp e$tag] rc $rc"
  return "$rc"
}
export -f task
ETAS="0.25 0.30 0.35 0.38 0.40 0.42 0.45 0.50 0.55 0.60 0.65 0.70 0.76 0.80 0.90 0.95"
for a in 1.3333333333333333 1.2 1.5; do for e in $ETAS; do echo "$a $e"; done; done | xargs -P "${SLURM_NTASKS:-24}" -L1 bash -c 'task $0 $1'
rc=$?
n_out=$(ls logs/l5_twoway/t115/mesh/*.json 2>/dev/null | wc -l)
echo "end $(date -Is); xargs rc $rc; $n_out mesh json files"
[ "$rc" -eq 0 ] && [ "$n_out" -ge 48 ] || exit 1
