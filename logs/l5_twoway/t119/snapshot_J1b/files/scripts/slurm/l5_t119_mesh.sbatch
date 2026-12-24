#!/bin/bash
# L5 T119 J1 (logs/l5_twoway/t119/): MESH-ONLY scan, before the pre-set: the nine matrix meshes as the code builds them (shell builder through the v2 cache, the quality gate on the final mesh, ring counts and spacing, aspect-ratio
# statistics, the participant's own mesh against the shell mesh's coordinates, the web floor on the two floor meshes).  No solve, no load, no twist.  One process per mesh; tool bytes checked against SNAP.
#   J1b (candidates; MESHLIST names them): sbatch --partition=sequana_cpu_bigmem --ntasks=4 --time=01:00:00 --job-name=t119_meshb --export=ALL,SNAP=logs/l5_twoway/t119/snapshot_J1b,MESHLIST="N20_S25 N20_S35 N30_S25 N30_S35" scripts/slurm/l5_t119_mesh.sbatch
#   J1:  sbatch --partition=sequana_cpu_bigmem --ntasks=9 --time=02:00:00 --job-name=t119_mesh --export=ALL,SNAP=logs/l5_twoway/t119/snapshot_J1 scripts/slurm/l5_t119_mesh.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=9
#SBATCH --output=logs/l5_twoway/t119/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T119 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t119/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t119" logs/l5_twoway/t119/mesh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T119 mesh scan start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t119.py | cut -c1-16)"
env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | sed 's/^/env: /'
task() { # mesh
  m=$1
  out=logs/l5_twoway/t119/mesh/${m}.json
  [ -s "$out" ] && { echo "[$m] exists, skipped"; return 0; }
  fl=""; case "$m" in N20_S20|N30_S30) fl="--floors";; esac
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t119.py mesh-one --mesh "$m" $fl --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$m] /"
  rc=${PIPESTATUS[0]}
  echo "[$m] rc $rc"
  return "$rc"
}
export -f task
export FILT
MESHLIST=${MESHLIST:-"N15_S30 N20_S15 N20_S20 N20_S30 N20_S40 N30_S20 N30_S30 N30_S40 N40_S30"}
printf '%s\n' $MESHLIST | xargs -P "${SLURM_NTASKS:-9}" -L1 bash -c 'task $0'
rc=$?
n_out=0; n_want=0
for m in $MESHLIST; do n_want=$((n_want+1)); [ -s logs/l5_twoway/t119/mesh/$m.json ] && n_out=$((n_out+1)); done
echo "end $(date -Is); xargs rc $rc; $n_out of $n_want mesh json files"
[ "$rc" -eq 0 ] && [ "$n_out" -eq "$n_want" ] || exit 1
