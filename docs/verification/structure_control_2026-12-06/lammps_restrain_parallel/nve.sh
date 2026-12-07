#!/bin/bash
name=$1
source /opt/conda/etc/profile.d/conda.sh; conda activate polymer-workflow
export OMP_NUM_THREADS=1
cp in/* . 2>/dev/null
R=${name}_structure_restraints.inc
run() {  # tag procs restr shake dt order nsteps
  mpirun --oversubscribe --bind-to none -n $2 lmp -in nve.in -var name $name -var tag $1 -var restr $3 -var rfile $R -var shake $4 -var dt $5 -var order $6 -var nsteps $7 > nvelmp_${name}_$1.out 2>&1
  echo "$1 exit $?"
}
run off_p16      16 0 1 1.0 0 20000
run k15_p16      16 1 1 1.0 0 20000
run k15_p16_after 16 1 1 1.0 1 20000
run k15_p16_dt05 16 1 1 0.5 0 40000
run k15_p16_noshake_dt05 16 1 0 0.5 0 40000
run off_p16_noshake_dt05 16 0 0 0.5 0 40000
run k15_p1        1 1 1 1.0 0 20000
run off_p1        1 0 1 1.0 0 20000
tar czf nve_${name}.tgz nve_${name}_*.log nvelmp_${name}_*.out chainT_${name}_*.txt 2>/dev/null
exit 0
