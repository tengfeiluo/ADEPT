#!/bin/bash
# The restraint files of the new form (dihedral terms of the topology) with LAMMPS and built cells:
# start of eq1 (read_data, restraint file, check file), then a restart and a data file read back with the
# guard file and the remove file, and a cell read without the restraint types (must stop). Run in the container.
source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
export OMP_NUM_THREADS=1
T=~/ADEPT2_st/stage_topo/2.Simulations
for spec in def:3:double_bonds def:4:double_bonds def:55:double_bonds off:17:all off:15:all off:6:all off:14:all off:10:all; do
  IFS=: read run task kinds <<< "$spec"
  d=~/ADEPT2_st/snap/$run/POLYMER_DATA_full/$task/POLYMER_DATA/MODEL
  pid=$(ls $d | head -1); cell=$d/$pid/amorphous_polymer_$pid.lmps
  smi=$(tr -d '\r' < ~/ADEPT2_fin/def/SMILES.csv | awk -F, -v p=$pid '$1==p{print $2}')
  [ -f "$cell" ] || { echo "$pid: no cell"; continue; }
  PID=$pid SMI="$smi" CELL=$cell KINDS=$kinds python mk.py
  # 1. the start of eq1 exactly as eq1_fresh.inc has it, up to the check file
  sed -n '1,/restr}.check/p' $T/eq1_fresh.inc | sed "s#../../MODEL/\${name}/amorphous_polymer_\${name}.lmps#$cell#" > a.in
  cat >> a.in <<'I'
thermo_style custom step pe edihed
run 0
print "RESULT1 dihedrals $(dihedrals) types $(extract_setting(ndihedraltypes)) edihed $(edihed:%.3f)"
write_restart t.rst
write_data t_eq1.data
I
  lmp -in a.in -var name $pid -var restrain 1 -var restr new_$pid.inc -log none > a_$pid.out 2>&1; rc=$?
  echo "  eq1 start: exit $rc; $(grep 'STRUCT\]\|^ERROR\|RESULT1' a_$pid.out | cut -c1-150 | tr '\n' ';')"
  # 2. restart read back: guard, 20 steps with SHAKE, then remove
  cat > b.in <<'I'
read_restart t.rst
include ${restr}.guard
thermo_style custom step pe edihed
fix SHAKE1 all shake 1e-4 1000 0 m 1.0
fix NVT all nvt temp 100 100 100
run 20
print "RESULT2 after restart: dihedrals $(dihedrals) edihed $(edihed:%.3f)"
unfix SHAKE1
include ${restr}.remove
fix SHAKE1 all shake 1e-4 1000 0 m 1.0
run 0
print "RESULT2 after remove: dihedrals $(dihedrals) types $(extract_setting(ndihedraltypes)) edihed $(edihed:%.3f)"
include ${restr}.remove
run 0
print "RESULT2 remove twice: dihedrals $(dihedrals)"
write_data t_hold.data
I
  mpirun --oversubscribe -n 4 lmp -in b.in -var restr new_$pid.inc -log none > b_$pid.out 2>&1; rc=$?
  echo "  restart, 4 processors: exit $rc; $(grep '^ERROR\|RESULT2' b_$pid.out | cut -c1-110 | tr '\n' ';')"
  # 3. data file of eq1 read back as eq2 does
  sed -n '1,/read_data/p' $T/eq2_fresh_read.inc | sed 's#${name}_eq1.data#t_eq1.data#' > c.in
  cat >> c.in <<'I'
include ${restr}.guard
kspace_style pppm 1e-4
thermo_style custom step pe edihed
run 0
print "RESULT3 eq1 data file read back: dihedrals $(dihedrals) types $(extract_setting(ndihedraltypes)) edihed $(edihed:%.3f)"
I
  lmp -in c.in -var restr new_$pid.inc -log none > c_$pid.out 2>&1; rc=$?
  echo "  data file: exit $rc; $(grep '^ERROR\|RESULT3' c_$pid.out | cut -c1-120 | tr '\n' ';')"
  # 4. a structure without the restraint types must stop at the guard
  sed -n '1,/kspace_style/p' $T/eq1_fresh.inc > e.in
  echo "read_data $cell" >> e.in; echo 'include ${restr}.guard' >> e.in; echo 'print "NOT STOPPED"' >> e.in
  lmp -in e.in -var restr new_$pid.inc -log none > e_$pid.out 2>&1; rc=$?
  echo "  cell without the restraint types: exit $rc; $(grep '^ERROR\|NOT STOPPED' e_$pid.out | cut -c1-130)"
done
