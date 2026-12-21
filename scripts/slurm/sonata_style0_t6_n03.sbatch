#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t6/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t6_n03 scripts/slurm/sonata_style0_t6_n03.sbatch
# sonata-style0-adoption T6 J1 / N03 (logs/sonata_style0/t6/README.md, written and hashed BEFORE this job): does the SONATA of this environment reproduce the STORED style-2 IEA-22 / IEA-3.4 station files?
# 3 + 3 stations rebuilt with tools/l3xm_t9_sonata.py --cutoff-style 2 (base, mesh 400) into NEW directories logs/sonata_style0/t6/n03/{iea22,iea34}; the comparison runs afterwards on the login node (sonata_style0_t6.py n03).
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=dfd31411cd9d0eefb888b109d700d8f7b233b81dcc24b3e23e541810f347c296
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc)"
echo "$README_SHA  logs/sonata_style0/t6/README.md" | sha256sum -c - || { echo "README of T6 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t6/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd22" "$TMPDIR/cwd34" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
OUT=$R/logs/sonata_style0/t6/n03
FILT='^yaml|^eta |^done|^noadh|Error|Traceback|FAILED|refusing|did not take'
( cd "$TMPDIR/cwd22" && $E/bin/python -u "$R/tools/l3xm_t9_sonata.py" "$R/tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml" "$OUT/iea22" 0.2068965517241379,0.5172413793103449,0.896551724137931 400 base --cutoff-style 2 2>&1 | grep -E "$FILT"; echo "iea22 exit ${PIPESTATUS[0]} $(date -Is)" ) &
( cd "$TMPDIR/cwd34" && $E/bin/python -u "$R/tools/l3xm_t9_sonata.py" "$R/tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml" "$OUT/iea34" 0.25,0.5,0.8 400 base --cutoff-style 2 2>&1 | grep -E "$FILT"; echo "iea34 exit ${PIPESTATUS[0]} $(date -Is)" ) &
wait
echo "end $(date -Is)"
