#!/bin/bash
# snapshot.sh <label> <run folder> <cluster> : copy the structures of every task (from the finished output, or from
# the scheduler's checkpoint store while the job runs) to ~/ADEPT2_st/snap/<label>/POLYMER_DATA_full/<task>/...
label=$1; run=$2; cluster=$3
S=$(condor_config_val SPOOL)/$((cluster % 10000))
out=~/ADEPT2_st/snap/$label; mkdir -p $out/POLYMER_DATA_full; cp $run/SMILES.csv $out/
declare -A proc_of
while read p t; do proc_of[$t]=$p; done < <(condor_q $cluster -af ProcId Args 2>/dev/null)
for td in $run/POLYMER_DATA_full/*/; do
  t=$(basename $td); src=""
  if [ -d $td/POLYMER_DATA/MODEL ]; then src=$td/POLYMER_DATA; state=finished
  elif [ -n "${proc_of[$t]}" ] && [ -d $S/${proc_of[$t]}/cluster$cluster.proc${proc_of[$t]}.subproc0/POLYMER_DATA ]; then
    src=$S/${proc_of[$t]}/cluster$cluster.proc${proc_of[$t]}.subproc0/POLYMER_DATA; state=running
  fi
  dst=$out/POLYMER_DATA_full/$t/POLYMER_DATA; mkdir -p $dst
  [ -z "$src" ] && { echo "$label task $t: nothing yet"; continue; }
  for m in $src/MODEL/*/; do
    pid=$(basename $m); mkdir -p $dst/MODEL/$pid $dst/OPTIMIZATION/$pid
    cp -u $m/amorphous_polymer_$pid.lmps $m/${pid}_structure_*.json $m/${pid}_structure_restraints.inc $m/${pid}_STRUCTURE_*.json $dst/MODEL/$pid/ 2>/dev/null
    o=$src/OPTIMIZATION/$pid
    cp -u $o/${pid}_eq1.data $o/${pid}_eq2.data $o/${pid}_STRUCTURE_*.json $o/${pid}_structure_check_*.json $dst/OPTIMIZATION/$pid/ 2>/dev/null
    prog="$(ls $o 2>/dev/null | grep -c 'eq1_[0-9]*.rst') eq1 restarts, eq2 step $(cat $o/${pid}_eq2_progress.dat 2>/dev/null | tail -1)"
    echo "$label task $t $pid ($state): cell $([ -f $dst/MODEL/$pid/amorphous_polymer_$pid.lmps ] && echo yes || echo NO), eq1 $([ -f $dst/OPTIMIZATION/$pid/${pid}_eq1.data ] && echo yes || echo no), eq2 $([ -f $dst/OPTIMIZATION/$pid/${pid}_eq2.data ] && echo yes || echo no); $prog"
  done
done
