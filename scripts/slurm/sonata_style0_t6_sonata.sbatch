#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t6/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t6_son scripts/slurm/sonata_style0_t6_sonata.sbatch
# sonata-style0-adoption T6 J4 (logs/sonata_style0/t6/README.md, written and hashed BEFORE this job): the style-0 SONATA sets of IEA-22 (etas_all.txt: 30 deck stations + 4 extras) and IEA-3.4 (etas.txt: 21 stations),
# base and noadh, mesh 400, --cutoff-style 0 given explicitly (read back and stamped by the tool), four independent processes into NEW directories logs/sonata_style0/t6/sonata/<blade>/<variant>.
# A failed station is recorded and NOT retried. Run only after the N03 control (job 1) is not a finding.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=dfd31411cd9d0eefb888b109d700d8f7b233b81dcc24b3e23e541810f347c296
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc)"
echo "$README_SHA  logs/sonata_style0/t6/README.md" | sha256sum -c - || { echo "README of T6 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t6/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
OUT=$R/logs/sonata_style0/t6/sonata
FILT='^yaml|^eta |^done|^noadh|Error|Traceback|FAILED|refusing|did not take'
build() { # blade yaml etasfile variant
  mkdir -p "$TMPDIR/cwd_$1_$4"
  ( cd "$TMPDIR/cwd_$1_$4" && $E/bin/python -u "$R/tools/l3xm_t9_sonata.py" "$2" "$OUT/$1/$4" "$(cat $3)" 400 $4 --cutoff-style 0 2>&1 | grep -E "$FILT"; echo "$1 $4 exit ${PIPESTATUS[0]} $(date -Is)" )
}
Y22=$R/tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml; Y34=$R/tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml
build iea22 "$Y22" $R/logs/l3xm/iea22/sonata/etas_all.txt base &
build iea22 "$Y22" $R/logs/l3xm/iea22/sonata/etas_all.txt noadh &
build iea34 "$Y34" $R/logs/l3xm/iea34/sonata/etas.txt base &
build iea34 "$Y34" $R/logs/l3xm/iea34/sonata/etas.txt noadh &
wait
echo "end $(date -Is)"
