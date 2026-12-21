#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=5
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t6/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t6_bd<NN> scripts/slurm/sonata_style0_t6_bd.sbatch <iea15|iea22|iea34>
# sonata-style0-adoption T6 J2 / J5 / J6 (logs/sonata_style0/t6/README.md, written and hashed BEFORE this job): OpenFAST v5 BeamDyn (p20 parked modal, then p60 static LC1-LC4 at scales 1e-4 / 2e-4) through tools/l3xm_t2_run.py
# (unmodified), five tasks in parallel: deck (control) + style-0 adh + style-0 noadh under logs/sonata_style0/t6/bd/s0, style-2 adh + noadh (control, the stored sets) under logs/sonata_style0/t6/bd/s2.
# Refuses to run unless the style-0 station directories pass the read-back gate (style, mesh, variant, yaml sha256, every station ok or listed failed). Output roots are NEW (the tool refuses an existing run directory).
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
B=${1:?blade (iea15, iea22 or iea34) as the first argument}
README_SHA=dfd31411cd9d0eefb888b109d700d8f7b233b81dcc24b3e23e541810f347c296
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) blade $B ntasks ${SLURM_NTASKS:-?}"
echo "$README_SHA  logs/sonata_style0/t6/README.md" | sha256sum -c - || { echo "README of T6 does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0/t6/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$B" in
  iea15) export L3XM_BD_GEOMETRY="$R/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_BeamDyn.dat"
         S0="--sonata adh=logs/sonata_style0/t2/base/r1 --sonata noadh=logs/sonata_style0/t2/noadh/r1"
         S2="--sonata adh=logs/l3v2/p7n71/sonata,logs/l3v2/p7n71/sonata_extra --sonata noadh=logs/l3v2/p7n71/sonata_noadh";;
  iea22|iea34) S0="--sonata adh=logs/sonata_style0/t6/sonata/$B/base --sonata noadh=logs/sonata_style0/t6/sonata/$B/noadh"
         S2="--sonata adh=logs/l3xm/$B/sonata/base --sonata noadh=logs/l3xm/$B/sonata/noadh";;
  *) echo "blade must be iea15, iea22 or iea34"; exit 2;;
esac
scripts/aeroenv.sh python tools/sonata_style0_t6.py gates --blade $B --out logs/sonata_style0/t6/gates_${B}_job${SLURM_JOB_ID:-login}.json > "$TMPDIR/gates.log" 2>&1 || { echo "style-0 read-back gate FAILED: refusing to run (see logs/sonata_style0/t6/gates_${B}_job${SLURM_JOB_ID:-login}.json)"; tail -5 "$TMPDIR/gates.log"; exit 4; }
echo "gate ok $(date -Is)"
A0="--blade $B --chord-divisions 20 --out-root $R/logs/sonata_style0/t6/bd/s0"; A2="--blade $B --chord-divisions 20 --out-root $R/logs/sonata_style0/t6/bd/s2"
mkdir -p logs/sonata_style0/t6/bd
scripts/aeroenv.sh python tools/l3xm_t2_run.py $A0 $S0 prep > logs/sonata_style0/t6/bd/${B}_s0_prep.log 2>&1; echo "prep s0 rc=$?"
scripts/aeroenv.sh python tools/l3xm_t2_run.py $A2 $S2 prep > logs/sonata_style0/t6/bd/${B}_s2_prep.log 2>&1; echo "prep s2 rc=$?"
task() { # tag variant  (A and S chosen by tag)
  local tag=$1 v=$2 A S
  if [ "$tag" = s0 ]; then A="$A0"; S="$S0"; else A="$A2"; S="$S2"; fi
  scripts/aeroenv.sh python -u tools/l3xm_t2_run.py $A $S modal --variant $v > logs/sonata_style0/t6/bd/${B}_${tag}_${v}_modal.log 2>&1; echo "$tag $v modal rc=$? $(date -Is)"
  scripts/aeroenv.sh python -u tools/l3xm_t2_run.py $A $S static --variant $v > logs/sonata_style0/t6/bd/${B}_${tag}_${v}_static.log 2>&1; echo "$tag $v static rc=$? $(date -Is)"
}
task s0 deck & task s0 adh & task s0 noadh & task s2 adh & task s2 noadh &
wait
scripts/aeroenv.sh python tools/l3xm_t2_run.py $A0 $S0 report > logs/sonata_style0/t6/bd/${B}_s0_report.log 2>&1; echo "report s0 rc=$?"
echo "end $(date -Is)"
