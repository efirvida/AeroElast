#!/bin/bash
# L5 T113 J0b: supplementary MESH-ONLY scan (no solve, no c_sc), before the pre-set: at eta 0.38 the ring count of F20 (265) has no equal-spacing partner among the J0 families (F30w 200, F30 294);
# N30 at span_aspect 1.15 ... 1.35 is meshed to find the span_aspect whose ring count is within the pre-set's 5 % of F20's.  The tool bytes are checked against the snapshot named by SNAP.
#   sbatch --partition=sequana_cpu_dev --ntasks=5 --time=00:19:00 --job-name=t113_meshb --export=ALL,SNAP=logs/l5_twoway/t113/snapshot_J0b scripts/slurm/l5_t113_mesh_b.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=5
#SBATCH --output=logs/l5_twoway/t113/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T113 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t113/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t113" logs/l5_twoway/t113/mesh_b
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
echo "job ${SLURM_JOB_ID:-login} T113 mesh scan b start $(date -Is); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t113.py | cut -c1-16)"
task() { # aspect
  asp=$1
  out=logs/l5_twoway/t113/mesh_b/F30_a${asp}_e038.json
  [ -s "$out" ] && { echo "[F30 a$asp e038] exists, skipped"; return 0; }
  scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -u tools/l5tw_t113.py mesh-one --family F30 --eta 0.38 --aspect "$asp" --out "$out" 2>&1 \
    | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics' | sed "s/^/[F30 a$asp e038] /"
  rc=${PIPESTATUS[0]}
  echo "[F30 a$asp e038] rc $rc"
  return "$rc"
}
export -f task
printf '%s\n' 1.15 1.2 1.25 1.3 1.35 | xargs -P 5 -L1 bash -c 'task $0'
rc=$?
n_out=$(ls logs/l5_twoway/t113/mesh_b/*.json 2>/dev/null | wc -l)
echo "end $(date -Is); xargs rc $rc; $n_out mesh json files"
[ "$rc" -eq 0 ] && [ "$n_out" -ge 5 ] || exit 1
