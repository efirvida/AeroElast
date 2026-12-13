#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t38/%x-%j.out
# L5 T38 (odd/tasks/l5-two-way.md T38): the read stages of tools/l5tw_t38_fluid_term.py as one SLURM job (`means` alone takes > 110 s: it re-reads every run.out of the 6 D / 8 D OLAF runs).
# usage (repo root; --ntasks is the only resource request; --partition and --time on the command line):
#   sbatch --partition=sequana_cpu_dev --ntasks=1 --time=00:19:00 --job-name=t38_read --export=ALL scripts/slurm/l5_t38_read.sbatch                    # means, wake, table (every wake), strips, converge
#   sbatch --partition=sequana_cpu_dev --ntasks=1 --time=00:10:00 --job-name=t38_conv --export=ALL,STAGES="converge" scripts/slurm/l5_t38_read.sbatch   # a subset: means | wake | table | strips | proxy | converge
#   sbatch --partition=sequana_cpu --ntasks=8 --time=00:45:00 --job-name=t38_readp --export=ALL,STAGES="means wake table strips proxy converge" scripts/slurm/l5_t38_read.sbatch   # the whole chain in one job (one submit slot)
#   TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_bigmem --ntasks=8 --time=01:00:00 --job-name=t38_scan_read --export=ALL,STAGES="means strips proxy scan" scripts/slurm/l5_t38_read.sbatch   # harvest of the OLAF regularisation scan (README section 13): scan.md / scan.json
# `proxy` runs the STAGE=proxy block of scripts/slurm/l5_t38_run.sbatch inside this allocation (needs `strips` first; ~13 min with 8 cores).
# Nothing is written outside logs/l5_twoway/t38/ (the tool's OUT) and $TMPDIR.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t38/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
T="scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py"
rc_all=0
echo "job ${SLURM_JOB_ID:-nojob} STAGES [${STAGES:-means wake table strips converge}] node ${SLURMD_NODENAME:-?} start $(date -Is)"
for s in ${STAGES:-means wake table strips converge}; do
  echo "stage $s start $(date -Is)"
  if [ "$s" = proxy ]; then
    STAGE=proxy bash scripts/slurm/l5_t38_run.sbatch || { rc_all=1; echo "stage proxy FAILED"; }
  elif [ "$s" = table ]; then
    for w in w1 w2 w4 w4z w6 w6z w8 w8z wz; do $T table --wake "$w" > /dev/null 2> "$TMPDIR/table_$w.err" || { rc_all=1; echo "table $w FAILED"; tail -3 "$TMPDIR/table_$w.err"; }; done
  else
    $T "$s" || { rc_all=1; echo "stage $s FAILED"; }
  fi
  echo "stage $s end $(date -Is)"
done
echo "end $(date -Is) rc $rc_all"
exit $rc_all
