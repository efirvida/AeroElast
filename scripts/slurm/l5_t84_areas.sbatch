#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t84/job-%x-%j.out
# usage: sbatch --partition=sequana_cpu_dev --job-name=t84_areas scripts/slurm/l5_t84_areas.sbatch
# L5 T84 step 2 (README section 7): SONATA mesh-only cell areas per material at eta 0.25 0.40 0.50 0.60 0.80, cutoff_style 2 (control, SONATA default) and 0 (route). conda env sonata, no aeroelast.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/t84/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
Y=tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
for S in 2 0; do
  $E/bin/python -u tools/l5tw_t84_sonata.py areas $Y logs/l5_twoway/t84/sonata_areas_style$S.json $S 0.25,0.40,0.50,0.60,0.80 2>&1 | grep -E "^eta |Error|Traceback|FAILED"
done
echo "end $(date -Is)"
