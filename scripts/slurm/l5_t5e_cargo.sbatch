#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --output=logs/l5_twoway/t5e/cargo-%x-%j.out
# L5 T5e: run the built aeroelast-solvers unit-test binary on a compute node.  MPI_Init fails on the login node and
# the cargo toolchain lives in /prj (not mounted on compute nodes), so the binary is built on the login node:
#   crates$ <env> cargo test -p aeroelast-solvers --lib --no-run     (CARGO_TARGET_DIR=$SCRATCH/tmp/l5_t5e/target,
#                                                                     RUSTFLAGS links libmpi.so.40 from /scratch/app/openmpi/4.1.4_gnu)
# and run here: EXE=<test binary> FILTER=<substring>.  Run via sbatch or `srun --jobid=<running dev job> --overlap bash <this>`.
set -uo pipefail
: "${EXE:?set EXE to the unit-test binary under \$SCRATCH/tmp/l5_t5e/target/debug/deps}" "${FILTER:=rotor_kg}"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export TMPDIR=$SCRATCH/tmp/l5_t5e/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
module load glu gcc/14.2.0_sequana >/dev/null 2>&1
GCC14_LIB=$(gcc -print-file-name=libstdc++.so.6 | xargs dirname)
export LD_LIBRARY_PATH=${GCC14_LIB}:$SCRATCH/venv/lib:$SCRATCH/venv/lib64:/scratch/app/openmpi/4.1.4_gnu/lib:${LD_LIBRARY_PATH:-}
"$EXE" "$FILTER" --test-threads=1 --nocapture 2>&1 | grep -v -i 'openib\|mlx5\|cables\|subnet' | tail -${TAILN:-60}
exit ${PIPESTATUS[0]}
