#!/bin/bash
# Copy the eq1 restart at step 1,070,000 (end of the 1000 K, 0.1 atm stage) and the built cell of every running
# job of the new runs out of the scheduler's checkpoint store, then check the structures and the chain temperatures.
cd ~/ADEPT2_st/early4
SP=$(condor_config_val SPOOL)
for spec in def4:16248823 all4:16248824 defq4:16248825; do
  IFS=: read label c <<< "$spec"
  for d in $SP/$((c % 10000))/*/cluster$c.proc*.subproc0/POLYMER_DATA ~/ADEPT2_fin4/$label/POLYMER_DATA_full/*/POLYMER_DATA; do
    for o in $d/OPTIMIZATION/*/; do
      [ -d "$o" ] || continue
      pid=$(basename $o); r=$o/${pid}_eq1_1070000.rst
      [ -f "$r" ] || continue
      mkdir -p cp/$label/$pid
      cp -u $r $d/MODEL/$pid/amorphous_polymer_$pid.lmps cp/$label/$pid/ 2>/dev/null
    done
  done
  echo "$label: $(ls cp/$label 2>/dev/null | tr '\n' ' ')"
done
SQ=/ospool/ap40/data/tengfei.luo/containers/adept-v4.sqsh
apptainer exec $SQ bash -c 'source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow && export ADEPT_STRUCTURE_RESTRAIN=all && python early_check.py ~/ADEPT2_st/stage_topo early4.csv def4=$HOME/ADEPT2_fin4/def4 all4=$HOME/ADEPT2_fin4/all4 defq4=$HOME/ADEPT2_fin4/defq4 > early4.log 2>&1; python chainT_data.py *_1070000.data > chainT4_1070000.csv' < /dev/null
cat early4.csv | cut -c1-170; cat chainT4_1070000.csv
