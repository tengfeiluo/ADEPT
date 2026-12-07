#!/bin/bash
# Does `fix restrain dihedral` apply its forces when the four atoms are on two processors?
# Four atoms along x; the processor boundary of a 2 x 1 x 1 grid is at x = 0. Run inside the ADEPT container.
source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow
export OMP_NUM_THREADS=1
lmp -h | sed -n 2p
for shift in 5.0 -0.6 -1.9; do
cat > p.data <<D
four atoms

4 atoms
1 atom types

-20 20 xlo xhi
-20 20 ylo yhi
-20 20 zlo zhi

Masses

1 12.0

Atoms

1 1 1 0.0 $(python3 -c "print($shift - 0.66)") 1.02 0.0
2 1 1 0.0 $(python3 -c "print($shift + 0.0)") 0.0 0.0
3 1 1 0.0 $(python3 -c "print($shift + 1.36)") 0.0 0.0
4 1 1 0.0 $(python3 -c "print($shift + 2.01)") 0.98 0.82
D
for np in 1 2; do
cat > p.in <<I
units real
atom_style full
boundary f f f
processors $np 1 1
read_data p.data
pair_style zero 8.0
pair_coeff * *
fix R all restrain dihedral 1 2 3 4 15 15 180
fix_modify R energy yes
run 0
print "RESULT E \$(f_R:%.4f) | f1 \$(fx[1]:%.3f) \$(fy[1]:%.3f) \$(fz[1]:%.3f) | f2 \$(fx[2]:%.3f) \$(fy[2]:%.3f) \$(fz[2]:%.3f) | f3 \$(fx[3]:%.3f) \$(fy[3]:%.3f) \$(fz[3]:%.3f) | f4 \$(fx[4]:%.3f) \$(fy[4]:%.3f) \$(fz[4]:%.3f) | net \$(fcm(all,x)*4:%.3f) \$(fcm(all,y)*4:%.3f) \$(fcm(all,z)*4:%.3f)"
I
r=$(mpirun --oversubscribe -n $np lmp -in p.in -log none 2>&1 | grep "^RESULT" | tail -1)
echo "atom 2 at x = $shift, $np processor(s): ${r#RESULT }"
done; done
