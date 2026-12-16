#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t52/t52-%x-%j.out
# L5 T52 follow-up, group 2 (README 4.2): two OpenFAST DT 0.01 runs of the T5d flexible deck, one process per run (serial binary):
#   R0 = unchanged physics, R1 = ShftTilt 0 (steady); both with OutFmt ES16.8E3 and the BeamDyn applied-load outputs (RootApplied*, DF*, DM* at the blade nodes). Nothing else is changed.
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=2 --job-name=t52_of_g2 scripts/slurm/l5_t52_of_g2.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t52/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
SRC=$SCRATCH/l5_twoway/t5d/of_flex
D=$SCRATCH/l5_twoway/t52/of_g2
BIN=$SCRATCH/conda-envs/openfast/bin/openfast
echo "job ${SLURM_JOB_ID:-login} start $(date -Is); README md5 $(md5sum logs/l5_twoway/t52/README.md)"
for R in R0 R1; do
  mkdir -p $D/$R/flex && ln -sfn $SCRATCH/l5_twoway/t3/common $D/$R/common
  for f in AeroDyn15.dat BeamDyn.dat ElastoDyn.dat IEA-15-240-RWT_BeamDyn_blade.dat run.fst; do cp $SRC/$f $D/$R/flex/$f; done
  sed -i 's/^"ES10.3E2"\( *OutFmt\)/"ES16.8E3"\1/' $D/$R/flex/run.fst
  sed -i 's/^\("TipRDxr, TipRDyr, TipRDzr"\)$/\1\n"RootAppliedFxr, RootAppliedFyr, RootAppliedFzr"\n"RootAppliedMxr, RootAppliedMyr, RootAppliedMzr"/' $D/$R/flex/BeamDyn.dat
  sed -i 's/^"RDzr"$/"RDzr"\n"DFxr"\n"DFyr"\n"DFzr"\n"DMxr"\n"DMyr"\n"DMzr"/' $D/$R/flex/BeamDyn.dat
done
sed -i 's/^-6.0\( *ShftTilt\)/0.0\1/' $D/R1/flex/ElastoDyn.dat
for R in R0 R1; do echo "== diff $R against $SRC"; for f in AeroDyn15.dat BeamDyn.dat ElastoDyn.dat IEA-15-240-RWT_BeamDyn_blade.dat run.fst; do diff $SRC/$f $D/$R/flex/$f | sed "s/^/[$f] /"; done; done
for R in R0 R1; do ( cd $D/$R/flex && $BIN run.fst > run.log 2>&1; echo "openfast $R exit $?" ) & done
wait
for R in R0 R1; do echo "== $R"; tail -n 3 $D/$R/flex/run.log; ls -la $D/$R/flex/run.out; done
echo "end $(date -Is)"
