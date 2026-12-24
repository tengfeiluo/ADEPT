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
# ADEPT2 structure control (restrain = 1): the restraint file adds dihedral terms to the topology, which
# needs room for two more dihedral types; the check file stops when they do not fit the built cell.
if "${restrain} > 1" then "print 'ERROR: the structure restraint file ${restr} is in the old fix restrain form; build the cell again'" "quit 1"
if "${restrain} == 1" then &
  "read_data       ../../MODEL/${name}/amorphous_polymer_${name}.lmps extra/dihedral/types 2 extra/dihedral/per/atom 6" &
else &
  "read_data       ../../MODEL/${name}/amorphous_polymer_${name}.lmps"
if "${restrain} == 1" then "include ${restr}"
if "${restrain} == 1" then "include ${restr}.check"
thermo          1000
thermo_style    custom step temp press etotal ke pe ebond eangle edihed eimp evdwl ecoul elong vol density lx ly lz
thermo_modify   flush yes
min_style       sd
minimize        1.0e-6 1.0e-7 10000 10000
min_style       fire
minimize        1.0e-6 1.0e-7 10000 10000
reset_timestep  0
# Remove center-of-mass drift: nothing else in this run conserves or resets linear momentum,
# and the drift builds up to tens of m/s over nanoseconds (it also biases the temperature).
velocity        all zero linear
fix             MOMZERO all momentum 1000 linear 1 1 1
timestep        0.1
fix             NVT1 all nvt temp 100 100 $(100.0*dt)
run             20000
unfix           NVT1
