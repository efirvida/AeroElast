#!/bin/bash
# sonata-style0-adoption T4 item 6c / C10 (logs/sonata_style0/t4/README_c10_c11_c05.md section 1, written and hashed BEFORE this job): the T5f cross-application (BeamDyn SONATA on the N20 coned mean loads, ours and
# AeroDyn's, and the coned shell) with the OLD blade + the STORED AeroDyn run (control) or the ADOPTED blade + the C04 adopted AeroDyn run. One tag per job; the control job goes first and gates the reading.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c10_old scripts/slurm/sonata_style0_t4_c10.sbatch old
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c10_ad  scripts/slurm/sonata_style0_t4_c10.sbatch adopted
#SBATCH --export=ALL
#SBATCH --output=logs/sonata_style0/t4/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
ADD_SHA=21f0202c3086e137267b8f64a1dba875058004cc85f5bbdac5201b543429102a
echo "$ADD_SHA  logs/sonata_style0/t4/README_c10_c11_c05.md" | sha256sum -c - || { echo "addendum of T4 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
TAG=${1:-}
case "$TAG" in
  old) BLADE=logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat; OFRUN=$SCRATCH/l5_twoway/t5d/of_flex/run.out ;;
  adopted) BLADE=logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat; OFRUN=$SCRATCH/tmp/sonata_style0/t4/c04/adopted/flex/run.out ;;
  *) echo "usage: $0 old|adopted"; exit 2 ;;
esac
OUT=logs/sonata_style0/t4/c10/cross_${TAG}.json
[ -e "$OUT" ] && { echo "refusing to overwrite $OUT"; exit 2; }
for f in "$BLADE" "$OFRUN" "$SCRATCH/l5_twoway/t5f/n20_means.npz"; do [ -f "$f" ] || { echo "missing input $f"; exit 2; }; done
mkdir -p logs/sonata_style0/t4/c10
export TMPDIR=$SCRATCH/tmp/sonata_style0/t4/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t5f/snap}
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
echo "job ${SLURM_JOB_ID:-login} T4 C10 $TAG start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD); snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null | cut -c1-60))"
echo "blade sha256 $(sha256sum $BLADE | cut -c1-16); AeroDyn run $OFRUN; env that reaches the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means "$SCRATCH/l5_twoway/t5f/n20_means.npz" --of-run "$OFRUN" --sonata "$BLADE" \
  --work "$SCRATCH/tmp/sonata_style0/t4/c10/${TAG}-${SLURM_JOB_ID:-login$$}" --out "$OUT" 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
rc=${PIPESTATUS[0]}
echo "c10 $TAG rc $rc end $(date -Is)"
[ -s "$OUT" ] || { echo "no output written"; exit 1; }
exit "$rc"
