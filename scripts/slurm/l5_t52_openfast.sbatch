#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:45:00
#SBATCH --output=logs/l5_twoway/t52/t52-%x-%j.out
# L5 T52 H-E1a: the T44 DT 0.00125 flexible OpenFAST deck re-run with the AeroDyn node outputs of the T5d deck (Mm, Cl, Cd, Cm, Theta, Phi, Curve added; nothing else changed).
# Serial binary (conda single precision, the one of T44). ~22 min on the T44 run: sequana_cpu, not the dev partition (20 min limit).
# usage (repo root): sbatch --partition=sequana_cpu --ntasks=1 --job-name=t52_of scripts/slurm/l5_t52_openfast.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
D=$SCRATCH/l5_twoway/t52/of_dt00125
export TMPDIR=$SCRATCH/tmp/l5_t52/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
echo "job ${SLURM_JOB_ID:-login} start $(date -Is); README md5 $(md5sum logs/l5_twoway/t52/README.md)"
echo "deck diff against the T44 deck (expect only the 7 added output lines):"; diff $SCRATCH/l5_twoway/t44/ref_dt00125/flex/AeroDyn15.dat $D/flex/AeroDyn15.dat
cd $D/flex && $SCRATCH/conda-envs/openfast/bin/openfast run.fst > run.log 2>&1; echo "openfast exit $?"
tail -n 3 run.log
echo "end $(date -Is)"
