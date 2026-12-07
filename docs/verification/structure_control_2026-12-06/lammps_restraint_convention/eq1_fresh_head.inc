# Start of lammps_eq1.in: read the generated cell, minimize, then 20000 x 0.1 fs NVT at 100 K
units           real
atom_style      full
boundary        p p p
bond_style      harmonic
angle_style     harmonic
dihedral_style  fourier
improper_style  cvff
pair_style      lj/cut 8.0
pair_modify     mix arithmetic tail yes
special_bonds   amber
neighbor        3.0 bin
neigh_modify    delay 0
kspace_style    none
read_data       ${cell}
if "${restrain} == 1" then "include ${restr}"   # ADEPT2: hold double bonds (and amides, esters) while hot
if "${restrain} == 1" then "include ${restr}.check"   # stops when the restraints do not fit the built cell
