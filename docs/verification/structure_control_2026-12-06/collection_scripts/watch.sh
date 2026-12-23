#!/bin/bash
# wait until enough eq1 or eq2 structures exist (spool or finished output), at most $2 minutes
want=$1; maxmin=$2; kind=${3:-eq1}
SP=$(condor_config_val SPOOL)
for i in $(seq 1 $((maxmin/5))); do
  n=0
  for c in 16248459 16248474 16248475 16248520 16248526 16248528 16248823 16248824 16248825; do
    sub=$((c % 10000))
    k=$(ls $SP/$sub/*/cluster$c.proc*.subproc0/POLYMER_DATA/OPTIMIZATION/*/*_$kind.data 2>/dev/null | wc -l)
    n=$((n + k))
  done
  m=$(ls ~/ADEPT2_an/off/POLYMER_DATA_full/*/POLYMER_DATA/OPTIMIZATION/*/*_$kind.data ~/ADEPT2_fin*/*/POLYMER_DATA_full/*/POLYMER_DATA/OPTIMIZATION/*/*_$kind.data 2>/dev/null | wc -l)
  echo "$(date +%H:%M) $kind in spool $n, in finished output $m; queue: $(condor_q 16248459 16248474 16248475 16248520 16248526 16248528 16248823 16248824 16248825 -af JobStatus | sort | uniq -c | tr '\n' ' ')"
  [ $((n + m)) -ge $want ] && exit 0
  sleep 300
done
