#!/bin/bash
# L5 T101 (logs/l5_twoway/t101/README.md + README_addendum1.md, hashed BEFORE this job): BeamDyn standalone on the style-0R blade, the T68 chain unchanged:
#   (1) `fields`: N20 loads (control against t92/bd_R.json, stops on failure) and N30 loads, rotor at 7.56 rpm and stopped (preload off), base / linear / nonlinear at r/R 0.6 / 0.8 / 0.95;
#   (2) `floor`: T82's discretisation variants on the 0R blade (gates G-D1 / G-D2 against t92/bd_R.json).
#   sbatch --wait --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t101_bd scripts/slurm/l5_t101_bd.sbatch
# BeamDyn cases under $SCRATCH/l5_twoway/t101/bd (outside the repository); products logs/l5_twoway/t101/{bd_fields,bd_floor}.json; job log logs/l5_twoway/t101/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t101/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
(cd logs/l5_twoway/t101 && sha256sum -c preset_sha256.txt) || { echo "README of T101 does not match its hash: refusing to run"; exit 3; }
for f in logs/l5_twoway/t101/addendum*_sha256.txt; do [ -e "$f" ] && { (cd logs/l5_twoway/t101 && sha256sum -c "$(basename "$f")") || { echo "addendum hash mismatch: $f"; exit 3; }; }; done
export TMPDIR=$SCRATCH/tmp/l5_t101/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t101/bd"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T101 BeamDyn start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); tool $(sha256sum tools/l5tw_t101_bd.py | cut -c1-16)"
ls -la /scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver
scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t101_bd.py fields --work "$SCRATCH/l5_twoway/t101/bd/fields" --out logs/l5_twoway/t101/bd_fields.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
r1=${PIPESTATUS[0]}; echo "fields rc $r1"
if [ "$r1" -ne 0 ]; then echo "fields failed: floor is not run"; exit "$r1"; fi
scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t101_bd.py floor --work "$SCRATCH/l5_twoway/t101/bd/floor" --out logs/l5_twoway/t101/bd_floor.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
r2=${PIPESTATUS[0]}; echo "floor rc $r2 end $(date -Is)"
exit "$r2"
