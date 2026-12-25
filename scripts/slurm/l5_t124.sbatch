#!/bin/bash
# L5 T124 (logs/l5_twoway/t124/DESIGN.md): static solves of tools/l5tw_t124.py for one state of the mesher, one process per entry of JOBS ("<threads>|<mesh>", separated by blanks).
#   T124_STATE=before JOBS="4|N20_S20 8|N30_S30" sbatch --partition=sequana_cpu_dev --ntasks=12 --time=00:20:00 --job-name=t124_before scripts/slurm/l5_t124.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --output=logs/l5_twoway/t124/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${T124_STATE:?}" "${JOBS:?}"
export TMPDIR=$SCRATCH/tmp/t124/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job $SLURM_JOB_ID T124 $T124_STATE [$JOBS] start $(date -Is); tree $(git rev-parse --short HEAD); nodes $SLURM_JOB_NODELIST; cpus here $SLURM_CPUS_ON_NODE"
n=0
for j in $JOBS; do
  n=$((n+1)); omp=${j%%|*}; mesh=${j#*|}
  (
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS="$omp" OPENBLAS_NUM_THREADS="$omp" python -u tools/l5tw_t124.py solve --mesh "$mesh" --state "$T124_STATE" 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed -u "s/^/[$n] /"
    rc=${PIPESTATUS[0]}; echo "[$n] ($mesh) rc $rc"; echo "$rc" > "$TMPDIR/rc_$n"
  ) &
done
wait
bad=0
for i in $(seq "$n"); do [ "$(cat "$TMPDIR/rc_$i" 2>/dev/null || echo 99)" = 0 ] || { echo "FAILED process $i"; bad=1; }; done
echo "end $(date -Is); failed=$bad"
exit $bad
