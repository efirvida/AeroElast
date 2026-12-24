#!/bin/bash
# L5 T122 (logs/l5_twoway/t122/README.md, hashed before this job): one tools/l5tw_t122.py process per entry of JOBS, "<cmd>/<mesh>/<mb>/<omp threads>[/<extra flag>]", separated by blanks.  JOBS and SNAP go through the environment.
#   SNAP=<dir> JOBS="solve/N20_S20/2/4/--smoke mesh/N20_S20/3/1" sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:20:00 --job-name=t122_smoke scripts/slurm/l5_t122.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t122/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?}" "${JOBS:?}"
(cd logs/l5_twoway/t122 && sha256sum -c preset_sha256.txt) || exit 3
sha256sum --quiet -c "$SNAP/tools_sha256.txt" || { echo "tool files do not match $SNAP"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t122/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job $SLURM_JOB_ID T122 [$JOBS] start $(date -Is); tree $(git rev-parse --short HEAD); snapshot $SNAP"
for j in $JOBS; do
  IFS=/ read -r cmd mesh mb omp extra <<< "$j"
  (
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS="$omp" OPENBLAS_NUM_THREADS="$omp" python -u tools/l5tw_t122.py "$cmd" --mesh "$mesh" --mb "$mb" ${extra:+$extra} 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$cmd $mesh mb$mb] /"
    rc=${PIPESTATUS[0]}; echo "[$cmd $mesh mb$mb] rc $rc"; echo "$rc" > "$TMPDIR/rc_${cmd}_${mesh}_$mb"
  ) &
done
wait
bad=0
for f in "$TMPDIR"/rc_*; do [ "$(cat "$f")" = 0 ] || { echo "FAILED $f"; bad=1; }; done
echo "end $(date -Is); failed=$bad"
exit $bad
