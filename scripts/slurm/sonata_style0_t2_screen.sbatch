#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t2/screen/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t2_screen scripts/slurm/sonata_style0_t2_screen.sbatch
# sonata-style0-adoption T2 closing step (logs/sonata_style0/t2/screen/README.md, written and hashed BEFORE this job): the v3 per-layer reader of the mass probe, UNCHANGED (sha256 checked below),
# at the 26 stations of the adopted deck grid, style 0, base variant, SONATA mesh 400, mesh only. A failed build is recorded and NOT retried. Output screen/layers_s0 (new; the reader refuses an existing one).
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=312e2f7dfad41d221526a6ffb662627857159df21a6ae2f890f5714ca84fad2a
READER_SHA=3a30ee04574713854f0f1469d5f4dc813b8817350c22edcf6096a17f68f0a034
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc)"
echo "$README_SHA  logs/sonata_style0/t2/screen/README.md" | sha256sum -c - || { echo "README of the screen does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
echo "$READER_SHA  logs/sonata_style0/t2/massprobe/layer_read.py" | sha256sum -c - || { echo "the reader is not the one used in job 11794912: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0_t2_screen/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t2/screen
ETAS=0,0.01,0.02,0.03,0.04,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1
cd "$TMPDIR/cwd" || exit 2
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
echo "== style 0 $(date -Is)"
$E/bin/python -u "$R/logs/sonata_style0/t2/massprobe/layer_read.py" "$YAML" "$OUT/layers_s0" 0 $ETAS 400 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take|exists"
echo "style 0 exit ${PIPESTATUS[0]} $(date -Is)"
echo "end $(date -Is)"
