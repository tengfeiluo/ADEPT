#!/bin/bash
name=$1; tag=$2; restrain=$3
source /opt/conda/etc/profile.d/conda.sh; conda activate polymer-workflow
export OMP_NUM_THREADS=1
cp in3/* . 2>/dev/null
mpirun --oversubscribe --bind-to none -n 16 lmp -in diag3b.in -var name $name -var tag $tag -var restrain $restrain -var restr new_$name.inc -var ecut 40 > lmp3b_${name}_${tag}.out 2>&1
echo "lammps exit $?"
grep -n "TRIGGER\|DONE\|ERROR\|STRUCT\]" lmp3b_${name}_${tag}.out | tail -30
tar czf diag3b_${name}_${tag}.tgz diag3b_${name}_${tag}.log lmp3b_${name}_${tag}.out chainTb_${name}_${tag}.txt 2>/dev/null
exit 0
