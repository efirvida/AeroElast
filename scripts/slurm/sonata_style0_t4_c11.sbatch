#!/bin/bash
# sonata-style0-adoption T4 item 6d / C11 (logs/sonata_style0/t4/README_c10_c11_c05.md section 2, written and hashed BEFORE this job): the T2 one-way gate (shell N20 vs BeamDyn deck and SONATA, production rated loads)
# with the OLD blade (control) or the ADOPTED blade. One tag per job; the control job goes first. Staged under $SCRATCH/tmp, the two result jsons are copied to logs/sonata_style0/t4/c11/<tag>/.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c11_old scripts/slurm/sonata_style0_t4_c11.sbatch old
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c11_ad  scripts/slurm/sonata_style0_t4_c11.sbatch adopted
#SBATCH --export=ALL
#SBATCH --output=logs/sonata_style0/t4/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
ADD_SHA=21f0202c3086e137267b8f64a1dba875058004cc85f5bbdac5201b543429102a
echo "$ADD_SHA  logs/sonata_style0/t4/README_c10_c11_c05.md" | sha256sum -c - || { echo "addendum of T4 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
TAG=${1:-}
case "$TAG" in
  old) BLADE=logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat ;;
  adopted) BLADE=logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat ;;
  *) echo "usage: $0 old|adopted"; exit 2 ;;
esac
DEST=logs/sonata_style0/t4/c11/$TAG
for f in t2_N20_base.json t2_N20_base_bd.json; do [ -e "$DEST/$f" ] && { echo "refusing to overwrite $DEST/$f"; exit 2; }; done
[ -f "$BLADE" ] || { echo "missing blade $BLADE"; exit 2; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t4/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t20/b43aa73a}
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
STAGE=$SCRATCH/tmp/sonata_style0/t4/c11/$TAG; [ -e "$STAGE/t2_N20_base.json" ] && { echo "refusing to reuse $STAGE"; exit 2; }; mkdir -p "$STAGE" "$DEST"
echo "job ${SLURM_JOB_ID:-login} T4 C11 $TAG start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD); snapshot $SNAP; blade sha256 $(sha256sum $BLADE | cut -c1-16)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t2_run.py 20 "$STAGE/t2_N20_base.json" --sonata "$BLADE" 2>&1 \
  | grep -v "^\s*$" | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" | tail -n 80
rc=${PIPESTATUS[0]}
echo "c11 $TAG rc $rc"
for f in t2_N20_base.json t2_N20_base_bd.json; do [ -s "$STAGE/$f" ] && cp -n "$STAGE/$f" "$DEST/$f" || { echo "missing result $f"; rc=1; }; done
echo "end $(date -Is)"
exit "$rc"
