#!/bin/bash
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --no-requeue
#SBATCH --output=logs/sonata_style0/t7/job-%x-%j.out
# sonata-style0-adoption T7 gate G-C1 (logs/sonata_style0/t7/README.md section 2, hashed BEFORE this job): the OLD blade in the copied decks reproduces the stored rows.
# pre_flex_w8, pre_flex_w8z: 4 s prefixes, OpenMP binary 8 threads (as the stored runs); old_flex_bem_lc, old_rigid_bem_lc: the whole 60 s, serial binary (as the stored runs), the two at once.
# Then `tools/sonata_style0_t7.py gate-prefix` -> logs/sonata_style0/t7/gate_prefix.json.  The decks must be fresh (an existing run.out is refused).
# usage (repo root): TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=s0t7_gate scripts/slurm/sonata_style0_t7_gate.sbatch
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22
WORK=$SCRATCH/tmp/sonata_style0/t7
export TMPDIR=$WORK/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
OMPX=$SCRATCH/openfast-5.0.0-dp-omp/bin/openfast; SERX=$SCRATCH/openfast-5.0.0-dp/bin/openfast
echo "job ${SLURM_JOB_ID:-nojob} node ${SLURMD_NODENAME:-?} nproc $(nproc) start $(date -Is)"
echo "$README_SHA  logs/sonata_style0/t7/README.md" | sha256sum -c - || { echo "README mismatch: refusing to run"; exit 3; }
for c in pre_flex_w8 pre_flex_w8z old_flex_bem_lc old_rigid_bem_lc; do
  [ -e "$WORK/$c/run.out" ] && { echo "$WORK/$c/run.out exists: refusing (never overwrite)"; exit 4; }
  (cd "$WORK/$c" && sha256sum -c "$R/logs/sonata_style0/t7/deck_sha_$c.txt") || { echo "deck $c does not match its manifest"; exit 3; }
done
[ "$(nproc)" -ge 8 ] || { echo "SPLIT ALLOCATION: nproc $(nproc) < 8"; exit 6; }
for c in pre_flex_w8 pre_flex_w8z; do
  echo "== $c OpenMP 8 threads $(date -Is)"; (cd "$WORK/$c" && OMP_NUM_THREADS=8 "$OMPX" run.fst > run.log 2>&1; echo "$c rc $?")
done
echo "== old BEM twins, serial, concurrently $(date -Is)"
for c in old_flex_bem_lc old_rigid_bem_lc; do (cd "$WORK/$c" && OMP_NUM_THREADS=1 "$SERX" run.fst > run.log 2>&1; echo "$c rc $?") & done
wait
for c in pre_flex_w8 pre_flex_w8z old_flex_bem_lc old_rigid_bem_lc; do echo "$c: $(tr '\r' '\n' < "$WORK/$c/run.log" | grep -c 'OpenFAST terminated normally') normal-termination line(s), last time $(tail -n 1 "$WORK/$c/run.out" | cut -c1-12)"; done
scripts/aeroenv.sh python tools/sonata_style0_t7.py gate-prefix 2>&1 | grep -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
rc=${PIPESTATUS[0]}
echo "gate-prefix rc $rc end $(date -Is)"
exit $rc
