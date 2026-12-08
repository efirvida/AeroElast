#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=02:00:00
#SBATCH --partition=sequana_cpu
#SBATCH --output=/scratch/leahk/eduardo.donestevez/tmp/ladder/case2-%j.out
# fsi-analytic-ladder T3 (case 2): the rotating-operator tests, including the slow mesh study.
# usage: EXT=<dir holding _aeroelast/ built from this tree> [PYTEST_ARGS="-k ..."] sbatch [--partition=...] scripts/slurm/ladder_case2.sbatch
# The worktree's src/ and tests/ are imported (PYTHONPATH), the raw extension first, never the installed editable main tree.
set -u
WT=/scratch/leahk/eduardo.donestevez/fem-shell-ladder
: "${EXT:?set EXT to the directory that contains _aeroelast/ (built from this worktree)}"
cd "$WT"
export TMPDIR=$SCRATCH/tmp/ladder/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$EXT:$WT/src:$WT
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
scripts/aeroenv.sh python -c "import aeroelast,_aeroelast;print('aeroelast',aeroelast.__file__);print('_aeroelast',_aeroelast.__file__)"
scripts/aeroenv.sh python -m pytest -q -p no:cacheprovider --basetemp="$TMPDIR/pytest" -s tests/validation/fsi_analytic/test_case2_rotating_operator.py ${PYTEST_ARGS:-} 2>&1 \
  | grep -v -i 'openib\|mlx5\|cables\|subnet'
exit ${PIPESTATUS[0]}
