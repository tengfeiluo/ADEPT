#!/bin/bash
# Which geometry does "fix restrain dihedral ... phi0" hold? Four atoms, cis (toy.data) and trans (toy_trans.data),
# argument 0 and 180, K = 15 kcal/mol. Run inside the ADEPT container: bash toy_test.sh
source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
lmp -h | sed -n 2p
for geom in toy toy_trans; do for arg in 0 180; do
cat > t.in <<I
units real
atom_style full
boundary f f f
read_data $geom.data
pair_style zero 5.0
pair_coeff * *
fix R all restrain dihedral 1 2 3 4 15 15 $arg
fix_modify R energy yes
thermo_style custom step pe f_R
run 0
I
e=$(lmp -in t.in 2>&1 | grep -A1 'Step  *PotEng' | tail -1 | awk '{print $3}')
echo "geometry $([ $geom = toy ] && echo 'cis  ' || echo trans), argument $arg: restraint energy $e kcal/mol"
done; done
