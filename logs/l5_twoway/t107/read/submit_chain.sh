#!/bin/bash
# T107 reading: submit one STEP at a time (AssocMaxSubmitJobLimit); usage: submit_chain.sh STEP...
cd /scratch/leahk/eduardo.donestevez/fem-shell
export RUN=$SCRATCH/l5_twoway/t107/n20_sv_tight60_t107_follow_axis_kgu_false-11796547 SNAP=$SCRATCH/tmp/l5_t107/readsnap
for step in "$@"; do
  for i in $(seq 1 200); do
    out=$(sbatch --job-name=t107_$step --export=ALL,RUN=$RUN,SNAP=$SNAP,STEP=$step scripts/slurm/l5_t107_read.sbatch 2>&1)
    case "$out" in Submitted*) echo "$step $out $(date -Is)"; break;; esac
    sleep 20
  done
done
