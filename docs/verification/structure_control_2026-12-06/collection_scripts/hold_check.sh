#!/bin/bash
# For every resumed hold cell (fin5 logs): final step of the eq2 data file, dihedral counts with and without
# the restraint terms, progress file, number of job starts, structure verdict after eq2.
cd ~/ADEPT2_fin4
printf "%-6s %-5s %-6s %-10s %-9s %-9s %-6s %-9s %-7s %-6s %s\n" run task pid step dih_eq1 dih_eq2 types progress density starts verdict
for d in def4 all4 defq4; do for f in $(ls $d/Log_Files/fin5.*.out 2>/dev/null | sort -t. -k2 -n); do
  t=$(echo $f | sed 's/.*fin5\.\([0-9]*\)\.out/\1/')
  base=$d/POLYMER_DATA_full/$t/POLYMER_DATA/OPTIMIZATION
  pid=$(ls $base 2>/dev/null | head -1); o=$base/$pid
  dat=$o/${pid}_eq2.data
  if [ -f "$dat" ]; then
    ts=$(head -1 $dat | sed 's/.*timestep = \([0-9]*\).*/\1/')
    nd2=$(grep -m1 ' dihedrals$' $dat | awk '{print $1}'); ndt=$(grep -m1 ' dihedral types$' $dat | awk '{print $1}')
  else ts=-; nd2=-; ndt=-; fi
  nd1=$(grep -m1 ' dihedrals$' $o/${pid}_eq1.data 2>/dev/null | awk '{print $1}')
  prog=$(tail -1 $o/${pid}_eq2_progress.dat 2>/dev/null)
  dl=$(wc -l < $o/${pid}_density.dat 2>/dev/null)
  st=$(grep -c 'DEBUG-MPI\] START' $f)
  v=$(grep -E "\[STRUCT\] $pid eq2: (PASS|FAIL)" $f | head -1 | sed 's/.*eq2: \([A-Z]*\).*/\1/')
  err=$(grep -c -E "chunk failed|ERROR" $f)
  printf "%-6s %-5s %-6s %-10s %-9s %-9s %-6s %-9s %-7s %-6s %s err_lines=%s\n" $d $t "$pid" "$ts" "${nd1:--}" "$nd2" "$ndt" "${prog:--}" "${dl:--}" "$st" "${v:--}" "$err"
done; done
