#!/bin/bash
# The production eq2 input (lammps_eq2_resume.in) at the start of the 300 K hold, on the restart files that the
# OSPool runs wrote at the end of the cooling ramp (step 5,000,000). usage: eq2_remove.sh <2.Simulations folder>
# 1. phase 2 from the end-of-ramp restart: must remove the restraint dihedrals and run (1000 steps here)
# 2. phase 2 again from the restart that step 1 wrote: nothing left to remove, must run
# Run in the container.
source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
export OMP_NUM_THREADS=1
T=$1
for spec in def4:3 def4:4 def4:55 all4:17 all4:10 all4:14 defq4:30; do
  IFS=: read run task <<< "$spec"
  src=~/ADEPT2_fin4/$run/POLYMER_DATA_full/$task/POLYMER_DATA
  pid=$(ls $src/MODEL | head -1)
  w=work_${run}_$pid; rm -rf $w; mkdir -p $w
  cp $src/OPTIMIZATION/$pid/${pid}_eq2_end.rst $w/; cp $src/MODEL/$pid/${pid}_structure_restraints.inc* $w/
  cd $w
  n0=$(grep -c '^create_bonds' ${pid}_structure_restraints.inc)
  for pass in 1 2; do
    upto=$((5000000 + 1000 * pass))
    mpirun --oversubscribe -n 4 lmp -in $T/lammps_eq2_resume.in -var name $pid -var resume 1 -var rstfile ${pid}_eq2_end.rst \
      -var phase 2 -var run_upto $upto -var ramp_steps 5000000 -var total_steps 13000000 -var incdir $T -var seg 1000 \
      -var restrain 1 -var restr $PWD/${pid}_structure_restraints.inc -log none > pass$pass.out 2>&1; rc=$?
    echo "$run $pid ($n0 restraint dihedrals) pass $pass: exit $rc; step $(tail -1 ${pid}_eq2_progress.dat 2>/dev/null); $(grep -E '^ERROR|^ +[0-9]+ dihedrals|total dihedrals|STRUCT\]' pass$pass.out | sed 's/^ *//' | cut -c1-90 | tr '\n' ';')"
  done
  cd ..
done
