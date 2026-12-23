#!/bin/bash
# L5 T110 (odd/tasks/l5-two-way.md T110; pre-set logs/l5_twoway/t110/README.md): the nine BEM OpenFAST cases of tools/l5tw_t110_matched.py, one single-threaded OpenFAST per task.
# Decks: scripts/aeroenv.sh python tools/l5tw_t110_matched.py decks   ($SCRATCH/l5_twoway/t110/<case>, written before the submission; never edited while the job is pending or running)
#   sbatch --partition=sequana_cpu_dev --ntasks=9 --time=00:19:00 --job-name=l5t110_run scripts/slurm/l5_t110_run.sbatch
# The job refuses to run if the pre-set README no longer matches its sha256; after the runs it reads the means (tools/l5tw_t110_matched.py means) and writes the report.
#SBATCH --export=ALL
#SBATCH --ntasks=9
#SBATCH --output=logs/l5_twoway/t110/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
( cd logs/l5_twoway/t110 && sha256sum -c preset_sha256.txt ) || { echo "pre-set README changed: refusing to run"; exit 2; }
export TMPDIR=$SCRATCH/tmp/l5_t110/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export OPENFAST=$SCRATCH/openfast-5.0.0-dp/bin/openfast
export RUNS=$SCRATCH/l5_twoway/t110
export CASES="s2_g_lc deck_g_lc deck_r_lc s0_g_lc s0r_g_lc deck_g_lc_d015 deck_r_lc_d015 deck_g_lc_d020 deck_r_lc_d020"
[ "$(echo $CASES | wc -w)" -eq "${SLURM_NTASKS:-9}" ] || { echo "ntasks ${SLURM_NTASKS:-?} != 9 cases"; exit 2; }
echo "job ${SLURM_JOB_ID:-login} T110 run start $(date -Is) nodes ${SLURM_JOB_NODELIST:-?}"
srun --ntasks="${SLURM_NTASKS:-9}" --exclusive bash -c 'set -u; cs=($CASES); c=${cs[$SLURM_PROCID]}; cd "$RUNS/$c" || { echo "no deck $c"; exit 2; }
  t0=$(date +%s); echo "case $c start $(date -Is) on $(hostname)"; "$OPENFAST" run.fst > run.log 2>&1; rc=$?
  echo "case $c rc $rc wall $(( $(date +%s) - t0 )) s; $(tr "\r" "\n" < run.log | grep -E "terminated normally|FATAL|Simulation CPU" | tr "\n" " ")"; exit $rc' 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "runs end $(date -Is)"
scripts/aeroenv.sh python -I tools/l5tw_t110_matched.py means 2>&1 | grep -v -i 'openib\|mlx5\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
scripts/aeroenv.sh python -I tools/l5tw_t110_matched.py report > logs/l5_twoway/t110/report.out 2>&1; echo "report rc $?"
echo "end $(date -Is)"
