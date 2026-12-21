#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t1/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t1_gate scripts/slurm/sonata_style0_t1_gate.sbatch
# sonata-style0-adoption T1, gates G-a / G-b (logs/sonata_style0/t1/README.md sections 2-3, written before this job): tools/l7n_sonata.py on the 26 deck stations + 0.555,
# mesh 400, base variant; G-a with the DEFAULT style (must be 0), G-b with --cutoff-style 2 (control). New output directories under logs/sonata_style0/t1/; re-submission safe (stations of
# the same style already written are skipped; another style or an unrecorded directory is refused by the tool). cwd = a scratch directory: beam_struct_eval writes anbax_BAR00.txt into it.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export TMPDIR=$SCRATCH/tmp/sonata_style0_t1/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t1
ETAS=0.0,0.01,0.02,0.03,0.04,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.555,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0
cd "$TMPDIR/cwd" || exit 2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) TMPDIR=$TMPDIR"
echo "== G-a: default style (adopted 0)"
$E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/gate_a" $ETAS 400 base 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing"
echo "G-a exit ${PIPESTATUS[0]} $(date -Is)"
echo "== G-b: --cutoff-style 2 (control)"
$E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/gate_b" $ETAS 400 base --cutoff-style 2 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing"
echo "G-b exit ${PIPESTATUS[0]} $(date -Is)"
echo "end $(date -Is)"
