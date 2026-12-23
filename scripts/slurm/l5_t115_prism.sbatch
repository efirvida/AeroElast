#!/bin/bash
# L5 T115 J2 (logs/l5_twoway/t115/README.md, hashed BEFORE this job): the free shell prisms F40x (N40, span_aspect 4/3: the spanwise size c / 30 of F30) at the 16 stations: the finer level of the N30 prism (G-sc-A, N30).
# One independent process per station (tools/l5tw_t115.py prism-one -> T113's family_builder, T100's arrays + sweep); an existing output is skipped.  Tool files are checked against the snapshot named by SNAP.
#   sbatch --partition=sequana_cpu_dev --ntasks=16 --time=00:19:00 --job-name=t115_prism --export=ALL,SNAP=logs/l5_twoway/t115/snapshot_J2 scripts/slurm/l5_t115_prism.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=16
#SBATCH --output=logs/l5_twoway/t115/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
(cd logs/l5_twoway/t115 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T115 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T115 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t115/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t115" logs/l5_twoway/t115/prism
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
echo "job ${SLURM_JOB_ID:-login} T115 prisms start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t115.py | cut -c1-16)"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
task() { # eta
  e=$1
  tag=$(awk -v e="$e" 'BEGIN{printf "%03d", e*100+0.5}')
  out=logs/l5_twoway/t115/prism/F40x_e${tag}.json
  [ -s "$out" ] && { echo "[F40x e$tag] exists, skipped"; return 0; }
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t115.py prism-one --family F40x --eta "$e" --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics' | sed "s/^/[F40x e$tag] /"
  rc=${PIPESTATUS[0]}
  echo "[F40x e$tag] rc $rc"
  return "$rc"
}
export -f task
printf '%s\n' 0.25 0.30 0.35 0.38 0.40 0.42 0.45 0.50 0.55 0.60 0.65 0.70 0.76 0.80 0.90 0.95 | xargs -P "${SLURM_NTASKS:-16}" -L1 bash -c 'task $0'
rc=$?
n_out=$(ls logs/l5_twoway/t115/prism/*.json 2>/dev/null | wc -l)
echo "end $(date -Is); xargs rc $rc; $n_out prism json files"
[ "$rc" -eq 0 ] && [ "$n_out" -ge 16 ] || exit 1
