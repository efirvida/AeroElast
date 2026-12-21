#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t5/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t5_ctl_bd scripts/slurm/sonata_style0_t5_bd.sbatch 2     (control: stored style-2 directories)
#                                   sbatch --partition=sequana_cpu_dev --job-name=s0t5_s0_bd  scripts/slurm/sonata_style0_t5_bd.sbatch 0     (adopted style-0 directories)
# sonata-style0-adoption T5 (logs/sonata_style0/t5/README.md, written and hashed BEFORE this job): the T71 BeamDyn harness (tools/l7n_bd.py, unmodified) `main` (D21) and `comp` (D23) through
# tools/sonata_style0_t5_bd.py, which refuses to run unless the station directories of the style build the declared table (README section 4). Same command for both styles.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
STYLE=${1:?style (2 = control, 0 = adopted)}
case "$STYLE" in 2) TAG=ctl;; 0) TAG=s0;; *) echo "style must be 0 or 2"; exit 2;; esac
README_SHA=b5135fc4fa6ee475c146a5963a59699f73cb5ae7d1819ec87072f1181d595952
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) style $STYLE tag $TAG ntasks ${SLURM_NTASKS:-?}"
echo "$README_SHA  logs/sonata_style0/t5/README.md" | sha256sum -c - || { echo "README of T5 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export T5_README_SHA256=$README_SHA
export TMPDIR=$SCRATCH/tmp/sonata_style0/t5/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$R/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export PYTHONPATH=$R
WORK=$SCRATCH/tmp/sonata_style0/t5/${TAG}_bd
mkdir -p logs/sonata_style0/t5/bd
for MODE in main comp; do
  echo "== $MODE $(date -Is)"
  scripts/aeroenv.sh python -u tools/sonata_style0_t5_bd.py $MODE --style $STYLE --work $WORK/$MODE --out logs/sonata_style0/t5/bd/${TAG}_${MODE}.json --ntasks 12 > $TMPDIR/$MODE.log 2>&1
  echo "$MODE exit $? $(date -Is)"
  grep -E "aeroelast.__file__|written|GATE|Error|Trace|FAILED|error|refusing" $TMPDIR/$MODE.log | cut -c1-220 | head -40
  echo "BeamDyn cases with an error entry in $MODE: $(grep -c ': .*Error\|\"error\"' $TMPDIR/$MODE.log)"
  cp $TMPDIR/$MODE.log logs/sonata_style0/t5/bd/${TAG}_${MODE}.log
done
echo "end $(date -Is)"
