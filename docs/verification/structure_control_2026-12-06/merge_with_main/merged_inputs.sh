#!/bin/bash
# The production eq1 and eq2 inputs after the merge with main (momentum removal), on cells of the OSPool runs.
# usage: merged_inputs.sh <2.Simulations folder>   (run in the container; 4 processors, short runs)
# A. eq1 phase 0 from the built cell (restraints added and checked, minimization, 20000 steps at 100 K)
# B. eq1 phase 2 from the restart of A (guard, 1000 steps of the heating ramp)
# C. eq2 phase 1 from the eq1 data file of the OSPool run (guard, 1000 steps of the cooling ramp)
# D. eq2 phase 2 from the end-of-ramp restart of the OSPool run (removal, 1000 steps), and once more from its restart
source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
export OMP_NUM_THREADS=1
T=$1
L="mpirun --oversubscribe -n 4 lmp"
info() { grep -E '^ERROR|^ +[0-9]+ dihedrals|Deleting|dihedrals? (before|after)|momentum' $1 | sed 's/^ *//' | cut -c1-80 | sort | uniq -c | sed 's/^ *//' | tr '\n' ';'; }
lastT() { awk '$1 ~ /^[0-9]+$/ && NF>=15 {l=$0} END{split(l,a," "); printf "step %s T %.0f K", a[1], a[2]}' $1; }
for spec in def4:4 all4:17 all4:10; do
  IFS=: read run task <<< "$spec"
  src=~/ADEPT2_fin4/$run/POLYMER_DATA_full/$task/POLYMER_DATA
  pid=$(ls $src/MODEL | head -1)
  w=$PWD/mwork_${run}_$pid; rm -rf $w; mkdir -p $w/MODEL/$pid $w/OPTIMIZATION/$pid
  cp $src/MODEL/$pid/amorphous_polymer_${pid}.lmps $src/MODEL/$pid/${pid}_structure_restraints.inc* $w/MODEL/$pid/
  R=$w/MODEL/$pid/${pid}_structure_restraints.inc
  n0=$(grep -c '^create_bonds' $R)
  cd $w/OPTIMIZATION/$pid
  $L -in $T/lammps_eq1_resume.in -var name $pid -var phase 0 -var rstfile none -var run_upto 20000 -var restrain 1 -var restr $R \
     -var rstprefix ${pid}_eq1 -var incdir $T -log none > A.out 2>&1; rc=$?
  echo "$run $pid ($n0 restraints) A eq1 fresh: exit $rc; $(lastT A.out); ok-file $(cat ${pid}_eq1_tmp.ok 2>/dev/null); $(info A.out)"
  mv ${pid}_eq1_tmp.rst ${pid}_eq1_20000.rst 2>/dev/null
  $L -in $T/lammps_eq1_resume.in -var name $pid -var phase 2 -var rstfile ${pid}_eq1_20000.rst -var run_upto 21000 -var restrain 1 -var restr $R \
     -var rstprefix ${pid}_eq1 -var incdir $T -log none > B.out 2>&1; rc=$?
  echo "$run $pid B eq1 ramp from restart: exit $rc; $(lastT B.out); ok-file $(cat ${pid}_eq1_tmp.ok 2>/dev/null); $(info B.out)"
  mkdir -p eq2 && cd eq2
  cp $src/OPTIMIZATION/$pid/${pid}_eq1.data .
  $L -in $T/lammps_eq2_resume.in -var name $pid -var resume 0 -var rstfile none -var phase 1 -var run_upto 1000 -var ramp_steps 5000000 \
     -var total_steps 13000000 -var incdir $T -var seg 1000 -var restrain 1 -var restr $R -log none > C.out 2>&1; rc=$?
  echo "$run $pid C eq2 ramp from eq1.data: exit $rc; $(lastT C.out); progress $(cat ${pid}_eq2_progress.dat 2>/dev/null); $(info C.out)"
  rm -f ${pid}_eq2_end.rst ${pid}_eq2_progress.dat
  cp $src/OPTIMIZATION/$pid/${pid}_eq2_5000000.rst ${pid}_eq2_end.rst
  for pass in 1 2; do
    upto=$((5000000 + 1000 * pass))
    $L -in $T/lammps_eq2_resume.in -var name $pid -var resume 1 -var rstfile ${pid}_eq2_end.rst -var phase 2 -var run_upto $upto \
       -var ramp_steps 5000000 -var total_steps 13000000 -var incdir $T -var seg 1000 -var restrain 1 -var restr $R -log none > D$pass.out 2>&1; rc=$?
    echo "$run $pid D$pass eq2 hold from end-of-ramp restart: exit $rc; $(lastT D$pass.out); progress $(cat ${pid}_eq2_progress.dat 2>/dev/null); $(info D$pass.out)"
  done
  cd $w/..
done
