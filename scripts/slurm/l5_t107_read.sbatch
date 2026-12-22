#!/bin/bash
# L5 T107 (odd/tasks/l5-two-way.md T107, S5 S6; logs/l5_twoway/t107/README_addendum1.md): the parts of the reading of the coupled N20 run 11796547 that need the participant, one STEP per job:
#   STEP = measure : tools/l5tw_t65_nodal.py measure  (the rigid twin built from the RUN'S OWN case/fluid.yaml = both follower keys on; gates R, N; lever block)         ~4 min -> $NODAL/measure.json
#          flex    : tools/l5tw_t65_nodal.py flex     (gate G1': nodal torque / thrust of the stored forces against the run's csv)                                     ~1 min -> $NODAL/flex.json
#          table   : tools/l5tw_t65_nodal.py table    (D1-D3 nodal + CCBlade diagnostic; needs measure, flex and the T61 long read's report.json in $LONG)                  <1 min -> $NODAL/table.{json,md}
#          replay  : tools/l5tw_t107_read.py replay   (the T107 replay of the run's OWN mean field, 4 option states: the hand-off and the own-field steps)                 ~5 min -> $OUT/replay_own.json
#          defc    : tools/l5tw_t107_read.py defc     (definition C on that field with bem.deformed_moment_axis off in the participant, T103 replay + table)               ~4 min -> $OUT/defc/
#          boxskin : tools/l5tw_t107_read.py boxskin  (ring and box_skin twist reads of that field at r/R 0.6 / 0.8 / 0.95, G-B0a)                                         ~1 min -> $OUT/boxskin.json
# Everything the job IMPORTS from aeroelast comes from a FROZEN snapshot of a COMMITTED tree (SNAP), proved in the job (exit 5); the job refuses (exit 3) unless
#   (a) the first line of $SNAP/COMMIT names a commit that contains every file of READ_TOOLS (default: this reading tool and the T107 replay tool) AND the working-tree copy of each equals the committed blob
#       (the tools run from the working tree, as every L5 sbatch: a tool edited after the commit does not run);
#   (b) $SNAP/src/aeroelast/solvers/bem/{force_projection,fsi_participant}.py equal that commit's blobs;
#   (c) the snapshot's .so is the T34 one (md5 below) and its src/aeroelast equals the src of the RUN'S OWN snapshot RUN_SNAP (default $SCRATCH/tmp/l5_t107/snap, read only): the rigid twin and the replays are the run's own code.
#       RUN_SNAP=none skips (c): ONLY for the rehearsal on another run.
# preparation (once, repo root, AFTER the parent committed tools/l5tw_t107_read.py; never touch $SCRATCH/tmp/l5_t107/snap):
#   S=$SCRATCH/tmp/l5_t107/readsnap; mkdir -p $S && git archive HEAD src/aeroelast | tar -x -C $S \
#     && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/*.so $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/__init__.py $S/src/_aeroelast/ \
#     && echo "HEAD $(git rev-parse HEAD)" > $S/COMMIT
# usage (the run must be COMPLETED 0:0; the T61 long read must exist in $LONG for STEP=table, replay, defc, boxskin; --export splits on commas):
#   sbatch --job-name=t107_measure --export=ALL,RUN=$SCRATCH/l5_twoway/t107/n20_sv_tight60_t107_follow_axis_kgu_false-11796547,SNAP=$SCRATCH/tmp/l5_t107/readsnap,STEP=measure scripts/slurm/l5_t107_read.sbatch
#   DRYONLY=true: run the checks (and the import proof) of a login node and stop.   OUT / LONG / NODAL default to logs/l5_twoway/t107/read, $OUT/long, $OUT/nodal.   The SLURM log: logs/l5_twoway/t107/read/job-<name>-<id>.out.
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --ntasks=4
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t107/read/job-%x-%j.out
set -uo pipefail
REPO=${REPO:-/scratch/leahk/eduardo.donestevez/fem-shell}
cd "$REPO" || exit 2
: "${RUN:?run dir of the T107 coupled run}" "${SNAP:?frozen snapshot of a committed tree}" "${STEP:?measure|flex|table|replay|defc|boxskin}"
: "${OUT:=logs/l5_twoway/t107/read}" "${DRYONLY:=false}" "${RUN_SNAP:=$SCRATCH/tmp/l5_t107/snap}" "${READ_TOOLS:=tools/l5tw_t107_read.py tools/l5tw_t107_replay.py}"
: "${LONG:=$OUT/long}" "${NODAL:=$OUT/nodal}" "${SO_MD5_EXPECTED:=8d1ae33ad5c32e2b6310420b5b270fb6}" "${SLURM_JOB_ID:=login$$}"
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t107_read/job-${SLURM_JOB_ID}; mkdir -p "$TMPDIR" "$OUT" "$NODAL"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID} T107 read STEP=$STEP start $(date -Is) run=$RUN snapshot=$SNAP dryonly=$DRYONLY"
case "$STEP" in measure|flex|table|replay|defc|boxskin) ;; *) echo "unknown STEP=$STEP"; exit 2 ;; esac
[ -f "$SNAP/COMMIT" ] || { echo "snapshot COMMIT file absent: $SNAP/COMMIT"; exit 2; }
COMMIT=$(head -n 1 "$SNAP/COMMIT" | awk '{print $NF}'); echo "snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
git cat-file -e "${COMMIT}^{commit}" 2>/dev/null || { echo "COMMIT $COMMIT is not a commit of this repository"; exit 3; }
for t in $READ_TOOLS; do
  git cat-file -e "$COMMIT:$t" 2>/dev/null || { echo "commit $COMMIT does not contain $t: commit the tool, then re-create the snapshot"; exit 3; }
  git show "$COMMIT:$t" | cmp -s - "$t" || { echo "working-tree $t differs from its blob in $COMMIT: not running an uncommitted tool"; exit 3; }
done
for f in src/aeroelast/solvers/bem/force_projection.py src/aeroelast/solvers/bem/fsi_participant.py; do
  git show "$COMMIT:$f" | cmp -s - "$SNAP/$f" || { echo "snapshot $f differs from its blob in $COMMIT"; exit 3; }
done
SO_MD5=$(md5sum "$SNAP"/src/_aeroelast/*.so | cut -c1-32)
[ "$SO_MD5" = "$SO_MD5_EXPECTED" ] || { echo "snapshot .so md5 $SO_MD5 != $SO_MD5_EXPECTED"; exit 3; }
if [ "$RUN_SNAP" != none ]; then
  [ -d "$RUN_SNAP/src/aeroelast" ] || { echo "the run's own snapshot $RUN_SNAP/src/aeroelast is absent (RUN_SNAP=none only for a rehearsal on another run)"; exit 3; }
  diff -rq -x __pycache__ "$RUN_SNAP/src/aeroelast" "$SNAP/src/aeroelast" > "$TMPDIR/snapshot_diff.txt" \
    || { echo "snapshot src differs from the run's own snapshot $RUN_SNAP:"; head -n 5 "$TMPDIR/snapshot_diff.txt"; exit 3; }
  echo "snapshot src/aeroelast equals the run's own snapshot $RUN_SNAP; .so md5 $SO_MD5"
fi
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; from aeroelast.solvers.bem import fsi_participant as fp, force_projection as fpm; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__, fp.__file__, fpm.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast, fp, fpm)) else 5)" 2>&1 | grep -v -i "$F"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
[ "$DRYONLY" = true ] && { echo "DRYONLY=true: checks and import proof done, stopped before STEP=$STEP"; exit 0; }
need() { [ -s "$1" ] || { echo "$1 absent: $2"; exit 2; }; }
rc=0
case "$STEP" in
  measure) scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py measure --run "$RUN" --out "$NODAL/measure.json" ;;
  flex)    scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py flex --run "$RUN" --out "$NODAL/flex.json" ;;
  table)   need "$NODAL/measure.json" "run STEP=measure first"; need "$NODAL/flex.json" "run STEP=flex first"; need "$LONG/report.json" "run the T61 long read first (addendum 1 step 3)"
           scripts/aeroenv.sh python -u tools/l5tw_t65_nodal.py table --run "$RUN" --measure "$NODAL/measure.json" --flex "$NODAL/flex.json" --report "$LONG/report.json" --out "$NODAL" ;;
  replay)  need "$LONG/means.npz" "run the T61 long read first"
           scripts/aeroenv.sh python -u tools/l5tw_t107_read.py replay --run "$RUN" --means "$LONG/means.npz" --src-root "$SNAP/src" --out "$OUT/replay_own.json" ;;
  defc)    need "$LONG/means.npz" "run the T61 long read first"
           scripts/aeroenv.sh python -u tools/l5tw_t107_read.py defc --run "$RUN" --means "$LONG/means.npz" --src-root "$SNAP/src" --out "$OUT/defc" ;;
  boxskin) need "$LONG/means.npz" "run the T61 long read first"
           scripts/aeroenv.sh python -u tools/l5tw_t107_read.py boxskin --means "$LONG/means.npz" --src-root "$SNAP/src" --out "$OUT/boxskin.json" ;;
esac 2>&1 | grep --line-buffered -v -i "$F"
rc=${PIPESTATUS[0]}
echo "STEP=$STEP rc $rc end $(date -Is)"
exit "$rc"
