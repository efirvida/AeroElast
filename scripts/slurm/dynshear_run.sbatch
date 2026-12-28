#!/bin/bash
# Coupled runs of the shear study (logs/dyn_shear/PRESET.md): cases/dyn_shear/$CASE with the frozen L5 code (snapshot of l5_t126_run.sbatch).
#   sbatch --partition=<p> --nodes=1 --ntasks=8 --time=8:00:00  --export=ALL,CASE=n20 scripts/slurm/dynshear_run.sbatch     (n30: --time=12:00:00)
# Not restart-safe. Never edit while a job is pending or running.
#SBATCH --job-name=dynshear
#SBATCH --no-requeue
#SBATCH --output=logs/dyn_shear/run-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell; cd "$REPO" || exit 2
SNAP=$SCRATCH/tmp/l5_t126/snap; RUN=$SCRATCH/dyn_shear/${CASE:?n20 or n30}-$SLURM_JOB_ID
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot differs from its SHA256"; exit 2; }
[ "$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)" = 8d1ae33ad5c32e2b6310420b5b270fb6 ] || { echo "extension md5"; exit 2; }
( cd logs/dyn_shear && tail -n 1 preset_sha256.txt | sed 's#logs/dyn_shear/##' | sha256sum -c - ) || exit 2
mkdir -p "$RUN" && cp -r "cases/dyn_shear/$CASE" "$RUN/case" || exit 3
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 TMPDIR=$SCRATCH/tmp/dynshear-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 RUST_LOG=info PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
cd "$RUN" || exit 2
"$REPO/scripts/aeroenv.sh" python -c "import aeroelast, _aeroelast; print(aeroelast.__file__, _aeroelast.__file__)" 2>/dev/null | tee proof.out
grep -q "^$SNAP/src/aeroelast" proof.out || { echo "the package is not the snapshot's"; exit 4; }
echo "snapshot $(cat "$SNAP/COMMIT") run $RUN start $(date -Is)"; sha256sum case/*
"$REPO/scripts/aeroenv.sh" aeroelast case/solid.yaml --workdir "$RUN" > solid.log 2>&1 & S=$!
sleep 5
"$REPO/scripts/aeroenv.sh" aeroelast-bem-fsi case/fluid.yaml --workdir "$RUN" > fluid.log 2>&1 & F=$!
wait $F; FR=$?; wait $S; SR=$?
echo "fluid $FR solid $SR end $(date -Is)"; tail -n 2 solid.log fluid.log | cut -c1-300
[ $FR -eq 0 ] && [ $SR -eq 0 ]
