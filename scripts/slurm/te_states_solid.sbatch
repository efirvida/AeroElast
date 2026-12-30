#!/bin/bash
# Trailing-edge states of the solid blade section (logs/te_states/PRESET.md). Finished cases are skipped, so a second submission completes the set.
#   sbatch --partition=sequana_cpu_dev --ntasks=24 --time=00:20:00 scripts/slurm/te_states_solid.sbatch
#SBATCH --job-name=testates
#SBATCH --output=logs/te_states/job-%j.out
set -u; R=/scratch/leahk/eduardo.donestevez/fem-shell; cd $R || exit 2
sha256sum -c logs/te_states/PRESET.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/te_states-$SLURM_JOB_ID PYTHONPATH=$R OMP_NUM_THREADS=5 CCX_NPROC_EQUATION_SOLVER=5 CCX_BIN=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso; mkdir -p $TMPDIR
station() { z=$1; shift; for s in "$@"; do
  o=logs/te_states/res/z${z}_$s.json; [ -s $o ] && continue
  case $s in A) f=0;; B|C) f=0.08;; C2) f=0.16;; esac
  d=$SCRATCH/te_states/run/z${z}_$s; mkdir -p $d; cp $SCRATCH/te_states/build/z${z}_f$f/{mesh.inp,all.inp,meta.json} $d/
  [ $s = B ] && { python3 $R/tools/te_states_soften.py $d/mesh.inp || { echo "$z $s soften FAILED"; continue; }; }
  t=$SECONDS; scripts/aeroenv.sh python tools/l7p_solid.py run $d > $d/run.log 2>&1 && scripts/aeroenv.sh python tools/l7p_solid.py analyze $d --json $o > $d/an.log 2>&1
  echo "z $z $s rc $? $((SECONDS-t)) s"; done; }
station 93.6 B C A C2 & station 81.9 B C A C2 & station 58.5 B C A & station 105.3 B C A C2 &
( E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl OMP_NUM_THREADS=1; unset PYTHONPATH; mkdir -p $TMPDIR/s; cd $TMPDIR/s
  python -u $R/tools/l7n_sonata.py $SCRATCH/te_states/soft.yaml $R/logs/te_states/sonata_B 0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95 400 base --cutoff-style 0 2>&1 | grep -E "^yaml|^eta |^done|Error|FAILED" ) &
wait
