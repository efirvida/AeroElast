#!/bin/bash
# L5 T123 (C)(ii), logs/l5_twoway/t123/README.md section 5: StaticNonlinearSolver as it is, one process per case; MUMPS chosen for its linear solves through PETSC_OPTIONS (the default is PETSc's own sequential LU). Otherwise as l5_t123.sbatch.
#   SNAP=<dir> JOBS="8|nl+--mesh+N20_S20+--load+L1" sbatch --partition=sequana_cpu --ntasks=32 --time=04:00:00 --job-name=t123_nl scripts/slurm/l5_t123_nl.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t123/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?}" "${JOBS:?}"
export T123_PETSC="-pc_factor_mat_solver_type mumps"
(cd logs/l5_twoway/t123 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || exit 3
sha256sum --quiet -c "$SNAP/tools_sha256.txt" || { echo "tool files do not match $SNAP"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t123/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job $SLURM_JOB_ID T123 [$JOBS] start $(date -Is); tree $(git rev-parse --short HEAD); snapshot $SNAP; nodes $SLURM_JOB_NODELIST; cpus here $SLURM_CPUS_ON_NODE"
n=0
for j in $JOBS; do
  n=$((n+1)); omp=${j%%|*}; args=${j#*|}; args=${args//+/ }
  (
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS="$omp" OPENBLAS_NUM_THREADS="$omp" ${T123_PETSC:+PETSC_OPTIONS="$T123_PETSC"} python -u tools/l5tw_t123.py $args 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed -u "s/^/[$n] /"
    rc=${PIPESTATUS[0]}; echo "[$n] ($args) rc $rc"; echo "$rc" > "$TMPDIR/rc_$n"
  ) &
done
wait
bad=0
for i in $(seq "$n"); do [ "$(cat "$TMPDIR/rc_$i" 2>/dev/null || echo 99)" = 0 ] || { echo "FAILED process $i"; bad=1; }; done
echo "end $(date -Is); failed=$bad"
exit $bad
