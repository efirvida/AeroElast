#!/bin/bash
# L5 T110 (odd/tasks/l5-two-way.md T110; pre-set logs/l5_twoway/t110/README.md section 2 and 6): BeamDyn p20 modal linearisation of the four blade tables (deck, SONATA style 2, style 0, style 0R), parked and rotating at 7.56 rpm.
# Cases: scripts/aeroenv.sh python tools/l5tw_t110_modal.py build   ($SCRATCH/l5_twoway/t110/modal/<id>, written before the submission; never edited while the job is pending or running)
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:15:00 --job-name=l5t110_modal scripts/slurm/l5_t110_modal.sbatch
# One OpenFAST linearisation + MBC3 post per task (stored: parked 13 s, rotating about 2.4 min); then the comparison against Zhou's Table 3.
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t110/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
( cd logs/l5_twoway/t110 && sha256sum -c preset_sha256.txt ) || { echo "pre-set README changed: refusing to run"; exit 2; }
export TMPDIR=$SCRATCH/tmp/l5_t110/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IDS=${IDS:-"deck_0 deck_7.56 s2_0 s2_7.56 s0_0 s0_7.56 s0r_0 s0r_7.56"}   # a rerun passes the failed ids: --export=ALL,IDS="s2_0 ..." with --ntasks=<their number>
[ "$(echo $IDS | wc -w)" -eq "${SLURM_NTASKS:-8}" ] || { echo "ntasks ${SLURM_NTASKS:-?} != $(echo $IDS | wc -w) cases"; exit 2; }
echo "job ${SLURM_JOB_ID:-login} T110 modal start $(date -Is) nodes ${SLURM_JOB_NODELIST:-?}"
srun --ntasks="${SLURM_NTASKS:-8}" --exclusive bash -c 'set -u; ids=($IDS); c=${ids[$SLURM_PROCID]}; t0=$(date +%s)
  scripts/aeroenv.sh python -I tools/l5tw_t110_modal.py run --case "$c" 2>&1 | tail -n 3; echo "case $c rc ${PIPESTATUS[0]} wall $(( $(date +%s) - t0 )) s"' 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "runs end $(date -Is)"
scripts/aeroenv.sh python -I tools/l5tw_t110_modal.py compare 2>&1 | grep -v -i 'openib\|mlx5\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "end $(date -Is)"
