#!/bin/bash
# sonata-style0-adoption T4 (logs/sonata_style0/t4/README.md, written and hashed BEFORE any job), items 1-3: BeamDyn standalone on the OLD blade (control, gates the adopted run) and on the ADOPTED blade:
#   D10  tools/l5tw_t84_bd.py run (field t64 and t51, T68 chain)      D15  tools/sonata_style0_t4.py d15-run (T82 variants)      D13  tools/sonata_style0_t4.py d13-run (T76 parked / rotating)
# Each block runs its control first; a failed control skips that block's adopted run (reported, exit code non-zero at the end). Blocks are independent.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=s0t4_bd scripts/slurm/sonata_style0_t4_bd.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/sonata_style0/t4/job-%x-%j.out
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=049473e22f6b735029bf7073f08ba4bafd852deb84003de22776dc430df538a8
echo "$README_SHA  logs/sonata_style0/t4/README.md" | sha256sum -c - || { echo "README of T4 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t4/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
OLD=logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat
NEW=logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat
W=$SCRATCH/tmp/sonata_style0/t4
O=logs/sonata_style0/t4
T4="scripts/aeroenv.sh python -u tools/sonata_style0_t4.py"
echo "job ${SLURM_JOB_ID:-login} T4 BeamDyn start $(date -Is); host $(hostname); tree $(git rev-parse --short HEAD)"
echo "blade sha256: old $(sha256sum $OLD | cut -c1-16) adopted $(sha256sum $NEW | cut -c1-16)"
mkdir -p "$O/d10" "$O/d15" "$O/d13" "$W/d10" "$W/d15" "$W/d13"
for f in $O/d10/bd_old.json $O/d10/bd_adopted.json $O/d15/bd_variants_old.json $O/d15/bd_variants_adopted.json $O/d13/bd_m5_old.json $O/d13/bd_m5_adopted.json; do
  [ -e "$f" ] && { echo "refusing to overwrite $f"; exit 2; }
done
filt() { grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"; }
rc=0
# ---- D10 (item 1)
echo "== D10 control: OLD blade $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t84_bd.py run --blade "$OLD" --work "$W/d10/bd_old" --out "$O/d10/bd_old.json" 2>&1 | filt; r=${PIPESTATUS[0]}; echo "d10 old rc $r"
g=1; if [ "$r" -eq 0 ]; then scripts/aeroenv.sh python tools/sonata_style0_t4.py d10-gate --new "$O/d10/bd_old.json" > "$O/d10/gate_control.out" 2>&1; g=$?; tail -n 1 "$O/d10/gate_control.out"; fi
if [ "$g" -eq 0 ]; then
  echo "== D10 control PASS; adopted $(date -Is)"
  scripts/aeroenv.sh python -u tools/l5tw_t84_bd.py run --blade "$NEW" --work "$W/d10/bd_adopted" --out "$O/d10/bd_adopted.json" 2>&1 | filt; r=${PIPESTATUS[0]}; echo "d10 adopted rc $r"; [ "$r" -ne 0 ] && rc=$r
else
  echo "== D10 control FAILED: adopted D10 run skipped"; rc=1
fi
# ---- D15 (item 2): the control also carries the stored-variant reproduction (d15-read --control)
echo "== D15 control: OLD blade $(date -Is)"
$T4 d15-run --blade "$OLD" --gate-ref logs/l5_twoway/t68/bd_t64.json --work "$W/d15/old" --out "$O/d15/bd_variants_old.json" 2>&1 | filt; r=${PIPESTATUS[0]}; echo "d15 old rc $r"
g=1; if [ "$r" -eq 0 ]; then scripts/aeroenv.sh python tools/sonata_style0_t4.py d15-read --new "$O/d15/bd_variants_old.json" --control --out "$O/d15/read_old" > "$O/d15/control.out" 2>&1; g=$?; grep -E '^control:' "$O/d15/control.out"; fi
if [ "$g" -eq 0 ]; then
  if [ -f "$O/d10/bd_adopted.json" ]; then
    echo "== D15 control PASS; adopted $(date -Is)"
    $T4 d15-run --blade "$NEW" --gate-ref "$O/d10/bd_adopted.json" --work "$W/d15/adopted" --out "$O/d15/bd_variants_adopted.json" 2>&1 | filt; r=${PIPESTATUS[0]}; echo "d15 adopted rc $r"; [ "$r" -ne 0 ] && rc=$r
  else
    echo "== D15 adopted skipped: no D10 adopted run to gate against"; rc=1
  fi
else
  echo "== D15 control FAILED: adopted D15 run skipped"; rc=1
fi
# ---- D13 (item 3): the control blocks on T76's own G-R R2 (SONATA rotating linear tip flap vs L180's stored BDlin, 1e-6)
echo "== D13 control: OLD blade $(date -Is)"
$T4 d13-run --blade "$OLD" --work "$W/d13/old" --out "$O/d13/bd_m5_old.json" 2>&1 | filt; r=${PIPESTATUS[0]}; echo "d13 old rc $r"
if [ "$r" -eq 0 ]; then
  echo "== D13 control PASS; adopted $(date -Is)"
  $T4 d13-run --blade "$NEW" --work "$W/d13/adopted" --out "$O/d13/bd_m5_adopted.json" --no-block 2>&1 | filt; r=${PIPESTATUS[0]}; echo "d13 adopted rc $r"; [ "$r" -ne 0 ] && rc=$r
else
  echo "== D13 control FAILED: adopted D13 run skipped"; rc=1
fi
echo "end $(date -Is) rc $rc"
exit "$rc"
