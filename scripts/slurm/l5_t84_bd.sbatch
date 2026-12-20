#!/bin/bash
# L5 T84 step 3(a) (README section 8): BeamDyn standalone, the T68 chain (field t64 = mean nodal loads of run 11790528), q0's discretisation, on the OLD SONATA blade (control, gate G-B1) and on the corrected blade (cutoff_style 0).
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t84_bd scripts/slurm/l5_t84_bd.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t84/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t84/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t84"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T84 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD)"
rc=0
for tag in old style0; do
  if [ "$tag" = old ]; then BL=logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat; else BL=logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat; fi
  echo "== blade $tag ($BL) $(date -Is)"
  scripts/aeroenv.sh python -u tools/l5tw_t84_bd.py run --blade "$BL" --work "$SCRATCH/l5_twoway/t84/bd_$tag" --out logs/l5_twoway/t84/bd_$tag.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
  r=${PIPESTATUS[0]}; echo "bd $tag rc $r"; [ "$r" -ne 0 ] && rc=$r
done
echo "end $(date -Is)"
exit "$rc"
