#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=12
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t5/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t5_ctl_s7 scripts/slurm/sonata_style0_t5_s7.sbatch 2     (control: stored style-2 directories)
#                                   sbatch --partition=sequana_cpu_dev --job-name=s0t5_s0_s7  scripts/slurm/sonata_style0_t5_s7.sbatch 0     (adopted style-0 directories)
# sonata-style0-adoption T5 (logs/sonata_style0/t5/README.md, written and hashed BEFORE this job): the T80 S-7 BeamDyn harness (tools/l7w_bd.py over tools/l7n_bd.py, both unmodified) through
# tools/sonata_style0_t5_bd.py (D22 / D24). The N20 shell mesh is built only for its geometry (rings, tangents, tip normal): V2_BLADE_CHORD_DIVISIONS=20, V2_BLADE_MESHER=gmsh, as T80's config.md.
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
export PYTHONPATH=$R V2_BLADE_CHORD_DIVISIONS=20 V2_BLADE_MESHER=gmsh
WORK=$SCRATCH/tmp/sonata_style0/t5/${TAG}_s7
mkdir -p logs/sonata_style0/t5/bd
scripts/aeroenv.sh python -u tools/sonata_style0_t5_bd.py s7 --style $STYLE --work $WORK --out logs/sonata_style0/t5/bd/${TAG}_s7.json --ntasks 12 > $TMPDIR/s7.log 2>&1
echo "s7 exit $? $(date -Is)"
grep -E "aeroelast.__file__|v2 mesh|tip-ring|BeamDyn cases|1-D integral|written|GATE|Error|Trace|FAILED|error|refusing" $TMPDIR/s7.log | cut -c1-240 | head -60
cp $TMPDIR/s7.log logs/sonata_style0/t5/bd/${TAG}_s7.log
echo "end $(date -Is)"
