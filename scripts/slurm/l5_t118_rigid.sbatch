#!/bin/bash
# L5 T118 (odd/tasks/l5-two-way.md T118, S20; pre-set logs/l5_twoway/trigaux/STEP_B_PRESET.md): the RIGID TWINS of the Step B cases (TG4-TG7): the production participant of the case's own fluid.yaml (follower keys off) at zero
# displacement, 24 azimuths, nodal and CCBlade definitions, the strip abscissa / twist datum and the rigid area (tools/l5tw_t118_read.py rigid).  CASE=t118_n20 | t118_n30.  Cheap (minutes): sequana_cpu_dev.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t118_rig20 --export=ALL,CASE=t118_n20 scripts/slurm/l5_t118_rigid.sbatch
# Code: the frozen snapshot of src (git HEAD 205ed275 src/aeroelast + the T34 .so, see scripts/slurm/l5_t118_run.sbatch); the tool is read from the working tree (untracked: its sha256 is printed and recorded).  Refuses to run when the
# Step B pre-set no longer matches its sha256.  Output $SCRATCH/l5_twoway/t118/rigid-<case>-<jobid>/rigid.json, copied to logs/l5_twoway/trigaux/step_b/rigid_<case>.json.
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/trigaux/step_b/rigid-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$REPO" || exit 2
: "${CASE:?CASE = t118_n20 | t118_n30}" "${SLURM_JOB_ID:=login$$}" "${SNAP:=$SCRATCH/tmp/l5_t118/snap}"
case "$CASE" in t118_n20|t118_n30) ;; *) echo "unknown CASE $CASE"; exit 2 ;; esac
STEPB=$REPO/logs/l5_twoway/trigaux/step_b
( cd "$STEPB/.." && sha256sum -c step_b/preset_sha256.txt ) || { echo "Step B pre-set changed or missing: refusing to run"; exit 2; }
[ "$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)" = 8d1ae33ad5c32e2b6310420b5b270fb6 ] || { echo "snapshot .so md5 differs"; exit 2; }
( cd "$SNAP" && sha256sum -c "$STEPB/snapshot_sha256.txt" ) || { echo "the snapshot's cases differ from the recorded hashes"; exit 3; }
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t118/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
OUT=$SCRATCH/l5_twoway/t118/rigid-${CASE#t118_}-${SLURM_JOB_ID}; mkdir -p "$OUT" || exit 2
FILTER='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID} T118 rigid twin of $CASE start $(date -Is) node $(hostname) snapshot $(cat $SNAP/COMMIT)"
sha256sum tools/l5tw_t118_read.py tools/l5tw_t5d_defs.py tools/l5tw_t64_ladder.py tools/l5tw_t65_nodal.py scripts/slurm/l5_t118_rigid.sbatch "$SNAP/cases/$CASE/fluid.yaml"
git rev-parse HEAD
scripts/aeroenv.sh python -c "import aeroelast, _aeroelast; print('IMPORT PROOF aeroelast', aeroelast.__file__, '| _aeroelast', _aeroelast.__file__)" 2>&1 | grep -v -i "$FILTER"
scripts/aeroenv.sh python -u tools/l5tw_t118_read.py rigid --yaml "$SNAP/cases/$CASE/fluid.yaml" --out "$OUT/rigid.json" 2>&1 | grep -v -i "$FILTER"
RC=${PIPESTATUS[0]}
cp -p "$OUT/rigid.json" "$STEPB/rigid_${CASE#t118_}.json" 2>/dev/null
echo "rigid rc $RC end $(date -Is)"
exit "$RC"
