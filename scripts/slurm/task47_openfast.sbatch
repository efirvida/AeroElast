#!/bin/bash
# IEA Wind Task 47, case V2.2, in OpenFAST 5.0.0: three cases at the same time (tools/task47_v22.py decks).
#   sbatch --partition=sequana_cpu --ntasks=3 --time=00:40:00 --job-name=t47of scripts/slurm/task47_openfast.sbatch
#SBATCH --output=logs/task47/openfast-%j.out
OPENFAST=$SCRATCH/openfast-5.0.0-dp/bin/openfast; export OMP_NUM_THREADS=1
for c in flex flex_weight rigid; do ( cd "$SCRATCH/task47/$c" && "$OPENFAST" run.fst > run.log 2>&1; echo "$c rc $? $(tr '\r' '\n' < run.log | grep -E 'terminated normally|FATAL')" ) & done; wait
