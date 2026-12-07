#!/bin/bash
name=$1; copy=$2
source /opt/conda/etc/profile.d/conda.sh; conda activate polymer-workflow
cp in/* . 2>/dev/null
mpirun --oversubscribe --bind-to none -n 16 lmp -in diag.in -var name $name -var copy $copy > lmp_${name}_${copy}.out 2>&1
echo "lammps exit $?"
grep -n "TRIGGER\|DONE\|ERROR" lmp_${name}_${copy}.out | tail -20
[ -f win_${name}_${copy}.dump ] && gzip win_${name}_${copy}.dump
tar czf diag_${name}_${copy}.tgz diag_${name}_${copy}.log lmp_${name}_${copy}.out win_${name}_${copy}.dump.gz 2>/dev/null
exit 0
