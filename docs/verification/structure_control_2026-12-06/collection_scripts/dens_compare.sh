#!/bin/bash
# Density and Rg after eq2 (pipeline result files) of the same polymer in the unrestrained and the restrained runs.
get() { # run_dir task
  o=$1/POLYMER_DATA_full/$2/POLYMER_DATA/OPTIMIZATION; pid=$(ls $o 2>/dev/null | head -1)
  [ -f $o/$pid/${pid}_eq2.data ] || { echo "-"; return; }
  ts=$(head -1 $o/$pid/${pid}_eq2.data | sed 's/.*timestep = \([0-9]*\).*/\1/')
  [ "$ts" = 13000000 ] || { echo "-"; return; }
  echo "$(cat $o/$pid/${pid}_density_result.dat 2>/dev/null | tr -d '\n')/$(cat $o/$pid/${pid}_Rg_result.dat 2>/dev/null | tr -d '\n')"
}
printf "%-5s %-18s %-18s %-18s %-18s\n" task off def def4 all4
for t in 3 4 25 26 55 6 7 8 10 14 15 17 22 56; do
  printf "%-5s %-18s %-18s %-18s %-18s\n" $t "$(get ~/ADEPT2_an/off $t)" "$(get ~/ADEPT2_fin/def $t)" "$(get ~/ADEPT2_fin4/def4 $t)" "$(get ~/ADEPT2_fin4/all4 $t)"
done
echo "RESP: task defq defq4"; for t in 29 30; do echo "$t $(get ~/ADEPT2_fin/defq $t) $(get ~/ADEPT2_fin4/defq4 $t)"; done
