#!/bin/bash
# L5 T113 J0: the MESH-ONLY configuration scan of the prism families (no solve, no c_sc): ring count, spacing, nodes, elements and the quality-gate verdict of every (family, eta) that the pre-set
# (logs/l5_twoway/t113/README.md, written AFTER this scan from its table) may use.  One process per mesh, PRISM_PAR at a time; a mesh whose output exists is skipped.  The scan is a configuration read
# (AGENTS.md rule 9: state what the code will build before running the analysis), so it needs no pre-set; the tool bytes it ran are checked against the snapshot named by SNAP.
#   sbatch --partition=sequana_cpu_dev --ntasks=28 --time=00:19:00 --job-name=t113_mesh --export=ALL,SNAP=logs/l5_twoway/t113/snapshot_J0 scripts/slurm/l5_t113_mesh.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=28
#SBATCH --output=logs/l5_twoway/t113/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T113 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t113/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t113" logs/l5_twoway/t113/mesh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
export PRISM_PAR=${PRISM_PAR:-${SLURM_NTASKS:-28}}
echo "job ${SLURM_JOB_ID:-login} T113 mesh scan start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t113.py | cut -c1-16); par $PRISM_PAR"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
task() { # family eta
  fam=$1; e=$2
  tag=$(awk -v e="$e" 'BEGIN{printf "%03d", e*100+0.5}')
  out=logs/l5_twoway/t113/mesh/${fam}_e${tag}.json
  [ -s "$out" ] && { echo "[$fam e$tag] exists, skipped"; return 0; }
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t113.py mesh-one --family "$fam" --eta "$e" --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics' | sed "s/^/[$fam e$tag] /"
  rc=${PIPESTATUS[0]}
  echo "[$fam e$tag] rc $rc"
  return "$rc"
}
export -f task
{ for e in 0.25 0.30 0.35 0.38 0.40 0.42 0.45 0.50 0.55 0.60 0.65 0.70 0.76 0.80 0.90 0.95; do for f in F30w F30 F20f F20; do echo "$f $e"; done; done
  for f in F40 F40w F40x; do echo "$f 0.25"; done; } | xargs -P "$PRISM_PAR" -L1 bash -c 'task $0 $1'
rc=$?
n_out=$(ls logs/l5_twoway/t113/mesh/*.json 2>/dev/null | wc -l)
echo "end $(date -Is); xargs rc $rc; $n_out mesh json files"
[ "$rc" -eq 0 ] && [ "$n_out" -ge 67 ] || exit 1
