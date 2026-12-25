#!/bin/bash
# L5 T125 (logs/l5_twoway/t125/README.md, hashed before this job): one process per entry of JOBS, "<threads>|<N or P>|<tool>+<arguments with + for blanks>", separated by blanks.  N = this repository (corrected mesher), P = the overlay with the pre-fix mesher (the control).  JOBS and SNAP go through the environment.
#   SNAP=<dir> JOBS="4|N|l5tw_t125.py+solve+--mesh+N20_S20+--smoke" sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:20:00 --job-name=t125_smoke scripts/slurm/l5_t125.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t125/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?}" "${JOBS:?}"
(cd logs/l5_twoway/t125 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || exit 3
sha256sum --quiet -c "$SNAP/tools_sha256.txt" || { echo "tool files do not match $SNAP"; exit 3; }
OVERLAY=$SCRATCH/tmp/t125/prefix
export TMPDIR=$SCRATCH/tmp/t125/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" logs/l5_twoway/t125/mesh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job $SLURM_JOB_ID T125 [$JOBS] start $(date -Is); tree $(git rev-parse --short HEAD); snapshot $SNAP; nodes $SLURM_JOB_NODELIST; cpus here $SLURM_CPUS_ON_NODE"
n=0
for j in $JOBS; do
  n=$((n+1)); IFS='|' read -r omp root args <<< "$j"; args=${args//+/ }
  case $root in N) r=$PWD; pp=$PWD; cache=$SCRATCH/tmp/t125/cache;; P) r=$OVERLAY; pp=$OVERLAY:$OVERLAY/src; cache=$SCRATCH/tmp/t125/cache_prefix;; *) echo "bad root $root"; exit 2;; esac
  mkdir -p "$cache"
  (
    scripts/aeroenv.sh env PYTHONPATH="$pp" V2_BLADE_CACHE_DIR="$cache" OMP_NUM_THREADS="$omp" OPENBLAS_NUM_THREADS="$omp" python -u "$r"/tools/$args 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed -u "s/^/[$n] /"
    rc=${PIPESTATUS[0]}; echo "[$n] ($root $args) rc $rc"; echo "$rc" > "$TMPDIR/rc_$n"
  ) &
done
wait
bad=0
for i in $(seq "$n"); do [ "$(cat "$TMPDIR/rc_$i" 2>/dev/null || echo 99)" = 0 ] || { echo "FAILED process $i"; bad=1; }; done
echo "end $(date -Is); failed=$bad"
exit $bad
