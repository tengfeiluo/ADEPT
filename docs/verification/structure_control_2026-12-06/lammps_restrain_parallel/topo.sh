#!/bin/bash
# Restraints as dihedral terms of the topology (dihedral_style fourier) instead of fix restrain:
# which form they hold, and whether the forces are complete on two processors. Run inside the ADEPT container.
source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
export OMP_NUM_THREADS=1
lmp -h | sed -n 2p
mk() {  # shift phi(deg of atom 4 about the 2-3 axis) -> p.data
python3 - "$1" "$2" <<'PY'
import sys, math
s, phi = float(sys.argv[1]), math.radians(float(sys.argv[2]))
# atom 1 in the xy plane (y > 0); atom 4 turned by phi from the cis position
p = [(s - 0.66, 1.02, 0.0), (s, 0.0, 0.0), (s + 1.36, 0.0, 0.0), (s + 1.36 + 0.65, 1.28 * math.cos(phi), 1.28 * math.sin(phi))]
open("p.data", "w").write("four atoms\n\n4 atoms\n1 atom types\n\n-20 20 xlo xhi\n-20 20 ylo yhi\n-20 20 zlo zhi\n\nMasses\n\n1 12.0\n\nAtoms\n\n"
    + "".join(f"{i+1} 1 1 0.0 {x:.6f} {y:.6f} {z:.6f}\n" for i, (x, y, z) in enumerate(p)))
PY
}
for case in "5.0 0 cis" "5.0 180 trans" "5.0 40 40deg" "-0.6 40 40deg,split-2|3" "-1.9 40 40deg,split-3|4" "0.3 40 40deg,split-1|2"; do
set -- $case
mk $1 $2
for np in 1 2; do
cat > p.in <<I
units real
atom_style full
boundary f f f
processors $np 1 1
dihedral_style fourier
read_data p.data extra/dihedral/types 2 extra/dihedral/per/atom 6
pair_style zero 8.0
pair_coeff * *
variable t0 equal extract_setting(ndihedraltypes)-1
variable t1 equal extract_setting(ndihedraltypes)
dihedral_coeff \${t0} 1 15.0 1 180
dihedral_coeff \${t1} 1 15.0 1 0
create_bonds single/dihedral \${t0} 1 2 3 4 special no
run 0
print "RESULT hold-cis type \${t0}: E \$(edihed:%.4f) | f1 \$(fx[1]:%.3f) \$(fy[1]:%.3f) \$(fz[1]:%.3f) | f4 \$(fx[4]:%.3f) \$(fy[4]:%.3f) \$(fz[4]:%.3f) | net \$(fcm(all,x)*4:%.3f) \$(fcm(all,y)*4:%.3f) \$(fcm(all,z)*4:%.3f)"
delete_bonds all dihedral \${t0}*\${t1} remove
create_bonds single/dihedral \${t1} 1 2 3 4 special no
run 0
print "RESULT hold-trans type \${t1}: E \$(edihed:%.4f) | net \$(fcm(all,x)*4:%.3f) \$(fcm(all,y)*4:%.3f) \$(fcm(all,z)*4:%.3f)"
delete_bonds all dihedral \${t0}*\${t1} remove
run 0
print "RESULT removed: E \$(edihed:%.4f), dihedrals \$(dihedrals)"
I
mpirun --oversubscribe -n $np lmp -in p.in -log none 2>&1 | grep "^RESULT\|ERROR" | sed "s/^RESULT/  $3, $np proc:/"
done; done
