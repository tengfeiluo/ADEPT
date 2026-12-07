source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
for spec in def:3:double_bonds def:4:double_bonds def:55:double_bonds off:17:all off:15:all off:6:all off:14:all; do
  IFS=: read run task kinds <<< "$spec"
  d=~/ADEPT2_st/snap/$run/POLYMER_DATA_full/$task/POLYMER_DATA/MODEL
  pid=$(ls $d | head -1); cell=$d/$pid/amorphous_polymer_$pid.lmps
  smi=$(tr -d '\r' < ~/ADEPT2_fin/def/SMILES.csv | awk -F, -v p=$pid '$1==p{print $2}')
  [ -f "$cell" ] || { echo "$pid: no cell"; continue; }
  PID=$pid SMI="$smi" CELL=$cell KINDS=$kinds python mk.py
  lmp -in real.in -var cell $cell -var restrain 1 -var restr new_$pid.inc -var name $pid > new_$pid.log 2>&1; rc=$?
  echo "  corrected file: lammps exit code $rc; $(grep 'STRUCT\]\|ERROR' new_$pid.log | cut -c1-170)"
  old=$d/$pid/${pid}_structure_restraints.inc
  if grep -q "^fix" $old 2>/dev/null; then
    cp new_$pid.inc.check old_$pid.inc.check; cp $old old_$pid.inc
    lmp -in real.in -var cell $cell -var restrain 1 -var restr old_$pid.inc -var name $pid > old_$pid.log 2>&1; rc=$?
    echo "  file as written before the fix: lammps exit code $rc; $(grep 'STRUCT\]\|ERROR' old_$pid.log | cut -c1-150 | tr '\n' ' ')"
  fi
done
