#!/bin/bash
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --no-requeue
#SBATCH --output=logs/sonata_style0/t7/job-%x-%j.out
# sonata-style0-adoption T7 R3 + R4 (logs/sonata_style0/t7/README.md, hashed BEFORE this job): the style-0 BEM twins of the Zhou configuration, 60 s, DT 0.01, loose coupling, serial binary (as the stored runs):
# flex_bem_lc (T2 style-0 blade) and rigid_bem_lc (the same blade, stiffness x1e3), at once; then the means (G-N: terminated normally and t_end >= TMax - 0.2 s) -> logs/sonata_style0/t7/means_style0.json.
# usage (repo root): TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=s0t7_short scripts/slurm/sonata_style0_t7_short.sbatch
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22
WORK=$SCRATCH/tmp/sonata_style0/t7
export TMPDIR=$WORK/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
SERX=$SCRATCH/openfast-5.0.0-dp/bin/openfast
echo "job ${SLURM_JOB_ID:-nojob} node ${SLURMD_NODENAME:-?} nproc $(nproc) start $(date -Is)"
echo "$README_SHA  logs/sonata_style0/t7/README.md" | sha256sum -c - || { echo "README mismatch: refusing to run"; exit 3; }
for c in flex_bem_lc rigid_bem_lc; do
  [ -e "$WORK/$c/run.out" ] && { echo "$WORK/$c/run.out exists: refusing (never overwrite)"; exit 4; }
  (cd "$WORK/$c" && sha256sum -c "$R/logs/sonata_style0/t7/deck_sha_$c.txt") || { echo "deck $c does not match its manifest"; exit 3; }
done
for c in flex_bem_lc rigid_bem_lc; do (cd "$WORK/$c" && OMP_NUM_THREADS=1 "$SERX" run.fst > run.log 2>&1; echo "$c rc $? $(date -Is)") & done
wait
scripts/aeroenv.sh python tools/sonata_style0_t7.py means --cases flex_bem_lc rigid_bem_lc 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "means rc $rc end $(date -Is)"
exit $rc
