#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:15:00
#SBATCH --partition=sequana_cpu_dev
#SBATCH --output=/scratch/leahk/eduardo.donestevez/tmp/ladder/cargo-%x-%j.out
# fsi-analytic-ladder T3 (case 2): run the aeroelast-solvers unit tests of the rotating operator on a compute node.
# Same recipe as ladder_cargo.sbatch; build on the login node first with the worktree's environment:
#   $SCRATCH/tmp/ladder/cargoenv_c2.sh cargo test -p aeroelast-solvers --lib --no-run    (cwd = <worktree>/crates)
# then: EXE=<test binary printed by cargo> FILTER=<substring> sbatch scripts/slurm/ladder_case2_cargo.sbatch
# FILTER examples: "setup::tests" (mass lumping, consistent a0), "rotating_frame_free_particle" and
# "install_rotating_operator" (rotor_fsi), "rotor_kg" (existing K_G rebuild tests, PRESERVE).
set -uo pipefail
: "${EXE:?set EXE to the unit-test binary under \$SCRATCH/tmp/ladder/target/debug/deps}" "${FILTER:=setup::tests}"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export TMPDIR=$SCRATCH/tmp/ladder/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
module load glu gcc/14.2.0_sequana >/dev/null 2>&1
GCC14_LIB=$(gcc -print-file-name=libstdc++.so.6 | xargs dirname)
export LD_LIBRARY_PATH=${GCC14_LIB}:$SCRATCH/venv/lib:$SCRATCH/venv/lib64:/scratch/app/openmpi/4.1.4_gnu/lib:/usr/lib64/psm2-compat:${LD_LIBRARY_PATH:-}
"$EXE" "$FILTER" --test-threads=1 --nocapture 2>&1 | grep -v -i 'openib\|mlx5\|cables\|subnet' | tail -${TAILN:-60}
exit ${PIPESTATUS[0]}
