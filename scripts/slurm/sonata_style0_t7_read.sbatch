#!/bin/bash
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --no-requeue
#SBATCH --output=logs/sonata_style0/t7/job-%x-%j.out
# sonata-style0-adoption T7 READ of the two long runs (logs/sonata_style0/t7/README.md, hashed BEFORE any run): means of flex_w8 and flex_w8z (965 MB run.out each, too heavy for the login node),
# G-N (terminated normally and t_end >= TMax - 0.2 s, in the means record), then the 8 D rows beside the stored ones -> means_style0.json, table_fc.{md,json}.
# usage (repo root, only after BOTH long jobs ended): TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=s0t7_read scripts/slurm/sonata_style0_t7_read.sbatch
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22
export TMPDIR=$SCRATCH/tmp/sonata_style0/t7/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
FILT='openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "job ${SLURM_JOB_ID:-nojob} node ${SLURMD_NODENAME:-?} start $(date -Is)"
echo "$README_SHA  logs/sonata_style0/t7/README.md" | sha256sum -c - || { echo "README mismatch: refusing to run"; exit 3; }
for j in 11794930 11794932; do echo "sacct $j: $(sacct -j $j -X -n -P -o State,ExitCode,Elapsed)"; done
scripts/aeroenv.sh python tools/sonata_style0_t7.py means --cases flex_w8 flex_w8z 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}; [ "$rc" -eq 0 ] || { echo "means rc $rc"; exit "$rc"; }
scripts/aeroenv.sh python tools/sonata_style0_t7.py read --stage fc 2>&1 | grep -v -i "$FILT"
echo "read rc ${PIPESTATUS[0]} end $(date -Is)"
