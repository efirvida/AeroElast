#!/bin/bash
# T131 dry validation, one job: (a) the stand-in chain on T71's run 11792251, (b) the twin / ring step alone on the finished T126 run cut_n20 (flat_cut, corrected mesher, fields kept)
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
SNAP=$SCRATCH/tmp/l5_t131/snap; C=logs/l5_twoway/t131/read_chain_check; mkdir -p $C/ring_step_on_t126_cut_n20
STEP=all STANDIN=true bash scripts/slurm/l5_t131_read.sbatch & A=$!
( export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TMPDIR=$SCRATCH/tmp/l5_t131/job-${SLURM_JOB_ID:-login}-ring; mkdir -p $TMPDIR
  scripts/aeroenv.sh python -u tools/l5tw_t131_read.py twin --case zhou_n20 --src-root $SNAP/src --run $SCRATCH/l5_twoway/t126/cut_n20-11800099 --means logs/l5_twoway/t128/cut_n20/long/means.npz \
    --ring-out $C/ring_step_on_t126_cut_n20/ring.json > $C/ring_step_on_t126_cut_n20/twin.log 2>&1; echo "ring step check rc $? at $(date -Is)" ) & B=$!
wait $A; echo "stand-in chain rc $?"; wait $B
