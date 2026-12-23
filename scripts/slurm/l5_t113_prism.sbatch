#!/bin/bash
# L5 T113 J1 (logs/l5_twoway/t113/README.md, hashed BEFORE this job): the free shell prisms (c_sc, h_sc, GJ) of the equal-spacing design: F20, F20f, F30w, F30 at the 16 stations (64), F30m at eta 0.38, F40w and F40x at 0.25
# (the N40 check) and the two G-proof prisms (F20 with the legacy band floor FORCED at 0.76 and 0.80): 69 independent processes (tools/l5tw_t113.py prism-one), PRISM_PAR at a time; an existing output is skipped.
# The tool files are checked against the snapshot named by SNAP; a failed task fails the job.
#   sbatch --partition=sequana_cpu_bigmem --ntasks=35 --time=01:30:00 --job-name=t113_prism --export=ALL,SNAP=logs/l5_twoway/t113/snapshot_J1 scripts/slurm/l5_t113_prism.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=35
#SBATCH --output=logs/l5_twoway/t113/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
(cd logs/l5_twoway/t113 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T113 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T113 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t113/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t113" logs/l5_twoway/t113/prism
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
export PRISM_PAR=${PRISM_PAR:-${SLURM_NTASKS:-35}}
echo "job ${SLURM_JOB_ID:-login} T113 prisms start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t113.py | cut -c1-16); par $PRISM_PAR"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
task() { # family eta floor stem
  fam=$1; e=$2; floor=$3; stem=$4
  tag=$(awk -v e="$e" 'BEGIN{printf "%03d", e*100+0.5}')
  out=logs/l5_twoway/t113/prism/${stem}_e${tag}.json
  [ -s "$out" ] && { echo "[$stem e$tag] exists, skipped"; return 0; }
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t113.py prism-one --family "$fam" --eta "$e" --floor "$floor" --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics' | sed "s/^/[$stem e$tag] /"
  rc=${PIPESTATUS[0]}
  echo "[$stem e$tag] rc $rc"
  return "$rc"
}
export -f task
ETAS="0.25 0.30 0.35 0.38 0.40 0.42 0.45 0.50 0.55 0.60 0.65 0.70 0.76 0.80 0.90 0.95"
{ echo "F40w 0.25 auto F40w"; echo "F40x 0.25 auto F40x"; echo "F30m 0.38 auto F30m"
  for f in F30w F30 F20f F20; do for e in $ETAS; do echo "$f $e auto $f"; done; done
  echo "F20 0.76 force F20force"; echo "F20 0.80 force F20force"; } | xargs -P "$PRISM_PAR" -L1 bash -c 'task $0 $1 $2 $3'
rc=$?
n_out=$(ls logs/l5_twoway/t113/prism/*.json 2>/dev/null | wc -l)
echo "end $(date -Is); xargs rc $rc; $n_out prism json files"
[ "$rc" -eq 0 ] && [ "$n_out" -ge 69 ] || exit 1
