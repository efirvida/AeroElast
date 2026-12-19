#!/bin/bash
# L5 T76 (README logs/l5_twoway/t76/README.md 3, gate G-E): the S-1 sections of L3 re-extracted on the current tree (tools/l5tw_t76_sections.py `run` = tests/validation/blade/v2 compute_s1_v2, the function of
# tools/l3v2_t18_section_to_response.py), N20 chord-scaled.  Recipe of logs/l3v2/t18.sbatch (copied, not edited).
#   sbatch --partition=sequana_cpu_dev --ntasks=1 --time=00:19:00 --job-name=t76_sections scripts/slurm/l5_t76_sections.sbatch
# Output: logs/l5_twoway/t76/s1_head.json; job log logs/l5_twoway/t76/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --output=logs/l5_twoway/t76/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t76/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$PWD
export V2_BLADE_CHORD_DIVISIONS=20
echo "job ${SLURM_JOB_ID:-login} T76 sections N=20 rev $(git rev-parse --short HEAD) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t76_sections.py run --out logs/l5_twoway/t76/s1_head.json
rc=$?
echo "sections rc $rc end $(date -Is)"
exit "$rc"
