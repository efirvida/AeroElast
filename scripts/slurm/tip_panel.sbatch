#!/bin/bash
# Nonlinear response of the trailing panels near the tip (logs/tip_panel/PRESET.md).
#   sbatch --partition=sequana_cpu --ntasks=48 --time=06:00:00 scripts/slurm/tip_panel.sbatch
#SBATCH --job-name=tippanel
#SBATCH --output=logs/tip_panel/job-%j.out
set -u; R=/scratch/leahk/eduardo.donestevez/fem-shell; cd $R || exit 2
sha256sum -c logs/tip_panel/PRESET.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/tippanel-$SLURM_JOB_ID OMP_NUM_THREADS=4 CCX_NPROC_EQUATION_SOLVER=4 PYTHONPATH=$R; mkdir -p $TMPDIR
C=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso; W=$SCRATCH/tip_panel; B=$SCRATCH/te_states/build/z105.3_f0.08; F=$W/build_fine
one() { b=$1; d=$W/$2; scripts/aeroenv.sh python tools/tip_panel.py write $b $d $3 $4 $5 > $d.write.log 2>&1 || { echo "$2 write FAILED"; return; }
  t=$SECONDS; (cd $d && timeout 5h $C run > ccx.log 2>&1); rc=$?; scripts/aeroenv.sh python tools/tip_panel.py read $d > $d/read.log 2>&1; echo "$2 ccx rc $rc read rc $? $((SECONDS-t)) s"; }
scripts/aeroenv.sh python tools/l7p_solid.py build --z 105.3 --nchord 8 --h 0.05 --hz 0.15 --nmid 5 --te-filler 0.08 --out $F > $W/build_fine.log 2>&1 & fine=$!
for e in held free; do for l in cp proj; do one $B ${e}_${l}_tiny $e $l tiny & one $B ${e}_${l}_static $e $l static & one $B ${e}_${l}_dyn $e $l dyn & done; done
wait $fine; echo "fine build rc $?"
for e in held free; do for l in cp proj; do ( one $F fine_${e}_${l}_lin $e $l lin; one $F fine_${e}_${l}_dyn $e $l dyn ) & done; done
wait
