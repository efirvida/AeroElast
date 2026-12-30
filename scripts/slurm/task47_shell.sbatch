#!/bin/bash
# IEA Wind Task 47, case V2.2: shell + BEM, 60 s, with the frozen code of the closing comparison (docs/validation-report/06-coupled-rotor.md).
#   sbatch --partition=sequana_cpu --nodes=1 --ntasks=8 --time=10:00:00 --job-name=t47n20 --export=ALL,CASE=v22_n20 scripts/slurm/task47_shell.sbatch
# N30: --time=14:00:00.  Not restart-safe.  Do not edit while a job is pending or running.
#SBATCH --no-requeue
#SBATCH --output=logs/task47/run-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell; cd "$REPO" || exit 2
: "${CASE:?}" "${MAXT:=60}"
SNAP=$SCRATCH/tmp/l5_t126/snap
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || exit 2
[ "$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)" = 8d1ae33ad5c32e2b6310420b5b270fb6 ] || exit 2
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export TMPDIR=$SCRATCH/tmp/task47-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
RUN=$SCRATCH/task47/$CASE-$SLURM_JOB_ID; mkdir -p "$RUN/case" && cp cases/task47/"$CASE"/* "$RUN/case/" || exit 3
sed -i "s|<max-time value=\"60\" />|<max-time value=\"$MAXT\" />|" "$RUN/case/precice-config.xml"
cd "$RUN" || exit 2
"$REPO/scripts/aeroenv.sh" python -c "import aeroelast,_aeroelast,os; print(aeroelast.__file__,_aeroelast.__file__); assert aeroelast.__file__.startswith('$SNAP') and _aeroelast.__file__.startswith('$SNAP')" || exit 4
sha256sum case/*; echo "run=$RUN start $(date -Is)"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0 RUST_LOG=info PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 2>/dev/null
"$REPO/scripts/aeroenv.sh" aeroelast case/solid.yaml --workdir "$RUN" > solid.log 2>&1 & S=$!
sleep 5
"$REPO/scripts/aeroenv.sh" aeroelast-bem-fsi case/fluid.yaml --workdir "$RUN" > fluid.log 2>&1 & F=$!
wait $F; FR=$?; wait $S; SR=$?
echo "fluid $FR solid $SR end $(date -Is)"; grep "BEM twist estimator" fluid.log | head -3 | cut -c1-400; tail -n 2 solid.log fluid.log | cut -c1-300
[ $FR -eq 0 ] && [ $SR -eq 0 ] && echo "$CASE COMPLETE"
