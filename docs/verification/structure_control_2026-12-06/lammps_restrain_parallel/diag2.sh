#!/bin/bash
name=$1; tag=$2; restr=$3; rfile=$4; ecut=${5:-40}
source /opt/conda/etc/profile.d/conda.sh; conda activate polymer-workflow
export OMP_NUM_THREADS=1
cp in/* . 2>/dev/null
MPI="mpirun --oversubscribe --bind-to none -n 16"
$MPI lmp -in diag2.in -var name $name -var tag $tag -var restr $restr -var rfile $rfile -var ecut $ecut > lmp2_${name}_${tag}.out 2>&1
echo "lammps exit $?"
grep -n "TRIGGER\|DONE\|ERROR" lmp2_${name}_${tag}.out | tail -30
# lead-up to the first three triggers, from the older of the two rolling restarts
for n in 1 2 3; do
  [ -f lead_${name}_${tag}_${n}.a ] || continue
  step=$(grep "^TRIGGER $n at step" lmp2_${name}_${tag}.out | awk '{print $5}')
  rst=$(ls -tr lead_${name}_${tag}_${n}.a lead_${name}_${tag}_${n}.b 2>/dev/null | head -1)
  [ -n "$step" ] && [ -n "$rst" ] || continue
  $MPI lmp -in lead.in -var name $name -var tag $tag -var n $n -var restr $restr -var rfile $rfile -var rst $rst -var upto $((step + 30)) > leadlmp_${name}_${tag}_${n}.out 2>&1
  echo "lead $n from $rst to $((step + 30)): exit $?"
  gzip -f lead_${name}_${tag}_${n}.dump
done
gzip -f trig_${name}_${tag}_*.dump 2>/dev/null
tar czf diag2_${name}_${tag}.tgz diag2_${name}_${tag}.log lmp2_${name}_${tag}.out trig_${name}_${tag}_*.dump.gz lead_${name}_${tag}_*.dump.gz lead_${name}_${tag}_*.log leadlmp_${name}_${tag}_*.out 2>/dev/null
exit 0
