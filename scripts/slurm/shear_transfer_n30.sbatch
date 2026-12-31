#!/bin/bash
# N30 blade from the N20 state at 75 % of the load (tools/shear_state_transfer.py), then its own equilibrium; $1 = budget in s
#SBATCH --job-name=shearn30
#SBATCH --output=logs/shell_shear_sign/job-n30t-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/shell_shear_sign/PRESET_shell.sha256 || exit 2
export TMPDIR=$SCRATCH/tmp/shearn30-$SLURM_JOB_ID OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 RAYON_NUM_THREADS=16; mkdir -p "$TMPDIR"
S=$SCRATCH/shear_sign_shell; T=$S/n30_from_n20_0.7500.npz
[ -s "$T" ] || scripts/aeroenv.sh python tools/shear_state_transfer.py $S/n20_half_0.7500.npz $T || exit 3
scripts/aeroenv.sh python tools/shear_sign_shell.py 30 "$1" 0.03 from75 $T 0.75; echo "rc $? $SECONDS s"
