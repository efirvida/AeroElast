#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t84/job-%x-%j.out
# usage: sbatch --partition=sequana_cpu_dev --job-name=t84_tables scripts/slurm/l5_t84_tables.sbatch
# L5 T84 step 2 (README section 7, gate G-A part ii): the 26 deck stations of tools/l7n_sonata.py + 0.555 (the neighbour T3 interpolates 0.55 from), cutoff_style 0. Stations already written are skipped (re-submission safe).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/t84/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
$E/bin/python -u tools/l5tw_t84_sonata.py tables tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml logs/l5_twoway/t84/sonata_style0 0 0.0,0.01,0.02,0.03,0.04,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.555,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0 2>&1 | grep -E "^eta |^done|Error|Traceback|FAILED"
echo "end $(date -Is)"
