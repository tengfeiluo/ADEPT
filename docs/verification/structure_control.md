# Verification record: structure control (builder, restraints, standing check)

Dates: December 6 to 7 and December 22 to 24, 2026. Branch `adept2-structure-control`. Machines: Mac (tests without LAMMPS) and
OSPool through ap40, container `adept-v4.sqsh` (builds and equilibrations). Raw output:
[structure_control_2026-12-06/](structure_control_2026-12-06/).

## 1. Definition

A built cell is **structurally right** when every chain in it is the polymer its repeat-unit SMILES
describes:

| Element | Target |
|---|---|
| Topology | cap-(repeat unit)n-cap, head to tail, the same n in every chain |
| Double bond with `/` or `\` in the SMILES | that geometry (cis or trans), every one |
| Double bond without a mark | no target at build; what was built must not change afterwards |
| Stereocenter with `@` or `@@` | that configuration, every one |
| Stereocenter the SMILES leaves open | the tacticity asked for (default atactic, meso probability 0.5) |
| Secondary amide | trans; at most 2% cis (built cell and after eq2; reported only for the 1000 K cell after eq1) |
| Ester | Z; at most 5% E (same stages) |
| Carbonate, carbamate, urea | counted and reported at every stage; no limit unless `ADEPT_CARBONATE_E_MAX` is set |
| Rings | no bond passes through a ring |
| Sanity | net charge, bond lengths within 0.3 A of the force field, no two atoms closer than 0.9 A |

An equilibrated cell is right when it still passes all of this **and** no stereocenter has inverted
and no double bond has changed between cis and trans since the build. Classical MD cannot break a
bond, so either change means the structure went through a state it should not reach.

## 2. Implementation

| File | Role |
|---|---|
| `3.Analysis/check_structure.py` | the check itself (step 1; record of its own tests in its docstring and `tests/test_check_structure.py`) |
| `1.AmorphousGeneration/apg_stereo.py` | control of chain growth, end caps and packing; writes the restraint file |
| `1.AmorphousGeneration/APG_gas.py`, `APG_qm.py` | call `apg_stereo.grow`, `end_cap`, `check_chain`, `pack` in place of the bare pysimm calls (five lines each) |
| `2.Simulations/lammps_eq1*.in`, `eq1_fresh.inc`, `lammps_eq2*.in` | read the restraint file while the cell is hot |
| `Files/checkpoint.sh` | `structure_restraint_vars` (hands the file to LAMMPS), `structure_gate` (runs the standing check) |
| `3.Analysis/structure_step.py` | the standing check as a pipeline step, with a result file per stage |
| `tests/test_apg_stereo.py`, `tests/test_structure_step.py` | tests without LAMMPS or pysimm |

### 2.1 Chain growth

pysimm's `random_walk` adds one repeat unit at a time. Its default places the unit by a simple
displacement and then relaxes the chain, which fixes neither the geometry of a double bond that
spans two units nor the configuration of a linking stereocenter. `apg_stereo` supplies the placement
instead (pysimm's `geometry_rule` hook):

1. **Dimer structures.** RDKit embeds the methyl-capped dimer of the repeat unit (ETKDG, then MMFF)
   many times. Only structures in which every double bond, stereocenter, amide and ester of the two
   units is as planned and within 30 degrees of planar are kept, sorted by the configurations of the
   open stereocenters (8 per class).
2. **Plan.** The sequence of configurations along the chain is drawn before growth: a Bernoulli
   sequence with the asked meso probability (isotactic = 1, syndiotactic = 0, atactic = 0.5, or any
   number), redrawn until its meso fraction is consistent with the target (binomial p >= 0.05).
3. **Placement.** The second unit of a dimer structure is laid over the real last unit (least-squares
   fit on the linking atom, its neighbors and its open valence), then turned about the new bond in
   30 degree steps. A placement is taken when the new unit is at least 1.7 A from the chain (3.0 A
   from units three or more back), the place where the following unit will bond is free, and a
   one-unit look-ahead finds room for that unit. If nothing is clear, the placement with the most
   room is taken; if even that has two atoms closer than 0.8 A, or two non-hydrogen atoms closer
   than 1.4 A, the chain is abandoned and grown again.
4. **Linking atoms that turn freely** (a CH2, an O, an NH with one non-hydrogen neighbor): their
   orientation, and the positions of their hydrogens, are taken from the dimer structure instead of
   from the relaxed chain.
5. **Relaxation.** After every unit the chain is energy-minimized (`ADEPT_GROWTH_RELAX=min`).
   pysimm's default also runs 2000 steps of dynamics first; see the finding in section 5.
6. **Acceptance.** The grown chain is compared with the plan unit by unit, and tested for bonds
   through rings, stretched bonds and close contacts. A chain that fails is grown again, up to
   `ADEPT_BUILD_ATTEMPTS` (8) times. After the CH3 ends are on, the full check runs on the chain
   (`<PID>_structure_check_chain.json`); a failure stops the build.

### 2.2 Packing

`system.replicate` places the chains at random with no overlap test. `apg_stereo.pack` repeats the
placement until no two atoms of different chains are closer than 2.0 A and no bond passes through a
ring (up to 100 placements, then at half the density, four rounds), then runs the full check on the
cell (`<PID>_structure_check_cell.json`).

### 2.3 Restraints for the hot stages

With the cell check the builder writes `<PID>_structure_restraints.inc`: one dihedral term per
element, E = K[1 - cos(phi - phi_target)] with K = 15 kcal/mol, which is zero in the target form and
30 kcal/mol in the opposite one. `ADEPT_STRUCTURE_RESTRAIN` chooses the elements: `double_bonds`
(default; C=C bonds with a cis or trans mark), `all` (also secondary amides and esters), `off`.
Carbonates, carbamates and ureas are never restrained (both forms are populated at room
temperature). The restraints are on for all of eq1 and for eq2 up to the end of the 1000 to 300 K
ramp, and off during the 300 K hold where density and Rg are recorded.

**How LAMMPS gets them.** The terms are ordinary dihedral terms of the topology, not a fix. The
start of eq1 reads the cell with room for two more dihedral types (`read_data ...
extra/dihedral/types 2 extra/dihedral/per/atom 6`) and includes the restraint file, which sets the
two types (`dihedral_style fourier`, one that holds 0 degrees and one that holds 180) and adds one
dihedral per element with `create_bonds single/dihedral`. From then on they are part of the
structure: restart files and `<pid>_eq1.data` carry them, and their energy is part of `edihed`. The
300 K hold of eq2 starts by removing them (`delete_bonds ... remove`); the two types stay in the
files, unused. Three small files are written with the restraint file:

| File | Read by | What it does |
|---|---|---|
| `.inc` | start of eq1 | the two types and the `create_bonds` lines |
| `.inc.check` | start of eq1, right after | restraint energy of the built cell (two `run 0`, with K = 0 and with K); stops LAMMPS (`quit 1`) above K per dihedral on average |
| `.inc.guard` | every later chunk of eq1, and the ramp of eq2 | stops LAMMPS when the structure read does not have the cell's dihedral types plus two |
| `.inc.remove` | start of the eq2 hold | the same test, then removes the terms (a second call removes nothing) |

A restraint file in the first form of this work (`fix restrain`) makes LAMMPS stop with a message.

**Why not `fix restrain`.** The restraints were first written with `fix restrain dihedral`. In the
LAMMPS of the container (22 Jul 2025, Update 4) that fix loses forces when the four atoms of a
dihedral are on more than one processor, which heats single chains (section 5.5). A dihedral term of
the topology is computed by the dihedral style, whose forces are complete in parallel.

**The angle convention.** One `fourier` term is E = K[1 + cos(phi - d)], and LAMMPS counts cis as 0
and trans as 180 degrees, so d is the angle to hold plus 180: d = 180 holds cis, d = 0 holds trans
(four-atom test, section 5.5). The check file tests this in every run: in the built cell every
restrained dihedral is in its target form, so the right energy is near zero and the wrong convention
gives 2K per dihedral.

### 2.4 Standing check

`structure_gate <PID> <stage>` runs `structure_step.py` after the build, before eq1 (stored outcome),
after eq1 and after eq2, and again (stored outcome) when the optimization step is skipped as
complete. It writes `<PID>_STRUCTURE_BUILD|EQ1|EQ2.result.json` in the common result format (value
1 = pass, 0 = fail; the numbers behind it under `details`) and the full report next to it. A failed
stage ends the run with exit code 3. A stored outcome is reused only for the same structure file
(SHA-1) and the same limits.

What fails at which stage:

| | Build | After eq1 (1000 K) | After eq2 (300 K) |
|---|---|---|---|
| Topology, marked double bonds, marked stereocenters, tacticity | fail | fail | fail |
| Stereocenter inverted, or double bond changed, since the build | | fail | fail |
| Bond through a ring, net charge, contacts | fail | fail | fail |
| A bond more than 0.30 A from its force-field length | fail | reported; fails above 0.60 A | fail |
| Cis amides above 2%, E esters above 5% | fail | reported | fail |
| Carbonates, carbamates, ureas not Z | reported | reported | reported (fail with `ADEPT_CARBONATE_E_MAX`) |

The eq1 cell is at 1000 K, where the amide and ester populations are not those of the material, so
they cannot fail that stage. The same holds for bond lengths: at 1000 K about one cell in twenty has
a bond 0.30 to 0.39 A from its force-field length at a given instant (section 5.4), so the eq1 cell
has a wider limit that only catches a structure that has come apart. Carbonates have no limit because nothing holds them and the force field
populates both forms (section 6).

### 2.5 Settings

| Variable | Default | Meaning |
|---|---|---|
| `ADEPT_STRUCTURE_CONTROL` | 1 | 0 builds as before (pysimm placement, no check inside the builder); the standing check still runs |
| `ADEPT_TACTICITY` | atactic | isotactic, syndiotactic, atactic, or a meso probability; `tacticity.csv` (PID,tacticity) next to `SMILES.csv` sets it per polymer |
| `ADEPT_STRUCTURE_RESTRAIN` | double_bonds | double_bonds, all, off; set it once for a run (build, eq1 and eq2 must agree) |
| `ADEPT_GROWTH_RELAX` | min | min, or md (pysimm's dynamics plus minimization) |
| `ADEPT_BUILD_ATTEMPTS` | 8 | chains grown before the build gives up |
| `ADEPT_PACK_ATTEMPTS`, `ADEPT_PACK_MIN_DIST` | 100, 2.0 A | packing |
| `ADEPT_CARBONATE_E_MAX` | none | allowed fraction of carbonate, carbamate and urea torsions that are not Z; unset = reported only |
| `ADEPT_STRUCTURE_STRICT` | 1 | 0: a failed check is recorded and the run goes on |
| `ADEPT_STRUCTURE_CHECK` | 1 | 0: the standing check is skipped |
| `ADEPT_STRUCTURE_DEBUG` | 0 | 1: one log line per placed unit; 2: also every placement tried at a dead end |

On OSPool `tacticity.csv`, when used, has to be in `transfer_input_files`.

## 3. Code check

All three test files run without LAMMPS and without pysimm; they pass on the Mac and inside the
OSPool container (`test_output_*.txt` in the output folder).

| Test file | Checks | What has a known answer |
|---|---|---|
| `tests/test_check_structure.py` | 109 | hand-typed cis and trans 2-butene, (R)- and (S)-2-fluorobutane, a zigzag vinyl chain with chosen sides, a ring with a bond through it; RDKit-built oligomers with stereochemistry chosen unit by unit |
| `tests/test_apg_stereo.py` | 72 | chains grown by the control with a stand-in for pysimm (the placement is the same code); the independent checker must find the planned double bonds, dyads, trans amides and Z esters, with no contact and no threaded ring; open linking atoms turned inside out on purpose must be turned back; the restraint file must name the right atoms with the right one of its two dihedral types, the check file must have the stop limit, the guard and remove files must stop on a structure without the restraint types; packing must reject cells in contact; every LAMMPS input removes the restraints after `kspace_style` is set (section 5.6) |
| `tests/test_structure_step.py` | 30 | a small pipeline folder with a built cell that is right and "equilibrated" cells with one double bond turned, one stereocenter inverted, one amide turned cis (passes at eq1, fails at eq2), one carbonate torsion turned E (passes; fails with a limit), one bond 0.40 A from its length (passes at eq1, fails at eq2), or a bond through a ring: exit codes, result files, stored outcome, the shell hook under `set -e` |

The builder and the checker share only the reading of the SMILES (which atom is which); the
measurement from coordinates in the checker was verified against hand-built structures in step 1.

## 4. Builds on OSPool

Thirty Gasteiger cells (the 26 rows of the build test, plus isotactic PP, syndiotactic PS, trans-PBD
and PMMA with meso probability 0.2) and five RESP cells were built on OSPool with the settings a
campaign would use (600 atoms per chain, six chains, default options). Full table:
`structure_control_tables.md` in the output folder.

| | Growth with dynamics (`md`, before the fix of section 5.1) | Growth with minimization only (`min`, default) |
|---|---|---|
| Gasteiger cells built and passing the check | 28 of 30 (PCTFE and PEI: no cell) | 30 of 30 |
| Chains accepted at the first attempt | 19 of 28 | 27 of 30 (PnBA 3, PCTFE 3, PMA 2 attempts) |
| Cells that used the last allowed attempt | 4 (aPP, PMMA, PVAc, isotactic PP) | 0 |
| Linking atoms turned inside out during growth, per chain | 0 to 24 | 0 in every chain |
| Closest contact at a placement | 0.41 to 2.81 A | 1.08 to 2.99 A |
| RESP cells | | 4 of 4 finished pass (cis-PI, cis-PBD, PS, PLA); PA6 was still in its charge fit |

Double bonds as built (every run): cis-PI 276 of 276 cis, cis-PBD 360 of 360 cis (both SMILES
spellings, Gasteiger and RESP), trans-PBD 360 of 360 trans.

Tacticity as built (meso dyads of the chain, final round):

| Asked | Polymer | Meso / dyads |
|---|---|---|
| isotactic | PP | 65 / 65 |
| syndiotactic | PS | 0 / 37 |
| meso probability 0.2 | PMMA | 5 / 38 |
| atactic (0.5) | aPP 26/65, PS 19/37, PMMA 20/38, PEMA 21/31, PnBA 14/28, PVC 57/99, PVAc 23/49, PCTFE 46/99, PPOX 28/59, PLA 33/66, PMA 26/49 | |

Built amides and esters: 0 of 192 amides cis (PA6); 0 E esters in PMMA (240), PEMA (198), PnBA (174),
PVAc (300), PLA (396), PET (318), PMA (300); 0 of 204 carbonate torsions E (PC). No built cell has a
bond through a ring, a bond more than 0.09 A from its force-field length, or a contact below 0.9 A.

Packing needs more placements with minimized chains, which are more extended (1 to 203 placements;
PE, isotactic PP, cis-PI, PET and PEO went to half or a quarter of the 0.01 g/cm3 start density).
The start density does not matter for the result: eq1 compresses the cell.

## 5. Findings during the work

### 5.1 pysimm's relaxation during growth turns the open chain end inside out

pysimm relaxes the chain after every added unit with 2000 steps of dynamics and a minimization. The
open linking atom has three neighbors at that point, and the dynamics invert it about half the time
(12 to 46 inversions per chain in PS, PMMA, PVAc, PCTFE and PDMS). The open valence then points into
the previous unit (1.13 A from a phenyl carbon in PS), every one of the 96 placements tried for the
next unit (8 dimer structures, 12 turns) clashes, and the chain is abandoned. With these polymers the
build used all its attempts or failed (PVAc and PCTFE in the first OSPool round, a PS chain with two
bonds through rings). With minimization only (`ADEPT_GROWTH_RELAX=min`, now the default) no linking
atom inverts and PS, PEI, PMMA, PDMS and PIB build at full length in one to three attempts, 40 to
80 s each. The old behavior remains available as `ADEPT_GROWTH_RELAX=md`.

### 5.2 The angle of `fix restrain dihedral` is the opposite of the LAMMPS documentation

The restraint files were first written with the angle the documentation asks for (0 for cis). The
first restrained equilibrations on OSPool then turned **every** restrained double bond over during
eq1: cis-PI 276 of 276 and cis-PBD 360 of 360 were trans after eq1. The standing check found it and
stopped both runs with exit code 3 before eq2. In the same round, PET with ester restraints
(`all`) went to non-numeric coordinates near 807 K in the ramp. The unrestrained runs of the same
polymers had no change (section 6).

Four-atom test in the LAMMPS of the container (`lammps_restraint_convention/toy_test.sh`), K = 15:

| Geometry | Argument 0 | Argument 180 |
|---|---|---|
| cis | 30 kcal/mol | 0 |
| trans | 0 | 30 kcal/mol |

So the argument is the target angle plus 180. After the correction, the restraint energy of seven
built cells, evaluated by LAMMPS with the head of the eq1 input (`run_real.sh`):

| Cell | Restrained | Energy with the corrected file (kcal/mol) | Energy with the file as first written | Stop limit |
|---|---|---|---|---|
| cis-PI | 276 double bonds | 1.9 | 8278.1 (LAMMPS stops, exit code 1) | 4140 |
| cis-PBD | 360 double bonds | 0.6 | 10799.4 (stops) | 5400 |
| trans-PBD | 360 double bonds | 2.5 | 10797.5 (stops) | 5400 |
| PA6 | 192 amides | 45.4 | | 2880 |
| PET | 318 esters | 64.8 | | 4770 |
| PMMA | 240 esters | 3.7 | | 3600 |
| PLA | 396 esters | 35.0 | | 5940 |

The source of this LAMMPS version agrees with the test: the documentation gives d = phi0 + 180 for
E = K[1 + cos(phi - d)], and `fix_restrain.cpp` uses the argument itself as d. All restrained runs
made before the correction were removed and repeated; the unrestrained runs and the runs of polymers
without restrained groups are not affected. The fix was later replaced altogether (section 5.5); the
check file of section 2.3 still tests the convention at the start of every eq1.

### 5.3 Polycarbonate: a quarter of the carbonate torsions are E at 1000 K

With the first form of the standing check, the PC run stopped after eq1: 52 of 204 carbonate torsions
E (25.5%) against the 5% ester limit. Carbonates are not restrained, the cell is at 1000 K, and step 1
found 10 to 23% E in the equilibrated pilot cells, so this is the force field's population and not a
build error. The rule was changed (section 2.4): populations cannot fail the 1000 K stage, and
carbonates, carbamates and ureas are reported without a limit unless one is set.

### 5.4 Bond lengths at 1000 K

The 0.30 A bond-length limit is safe at 300 K but not at the anneal temperature. In 69 cells read from
the checkpoint after the ramp (1000 K, 0.1 atm, step 1,070,000; 50 unrestrained, 19 restrained), the
bond farthest from its force-field length was 0.19 to 0.29 A away in 65 cells and beyond 0.30 A in
four: PIB 0.36 A and PCTFE 0.31 A (both unrestrained), PMA 0.36 A and PMMA 0.39 A (ester restraints).
All are backbone C-C bonds, and crowded backbones have the most bonds beyond 0.20 A (PCTFE 42, PMMA 15
to 21, PIB 14 to 18, against 0 to 2 in PPO, PEO and PA6). With the 0.30 A limit about one run in
twenty could stop at the eq1 check for a thermal fluctuation. The eq1 cell therefore has its own limit
(0.60 A, `BOND_DEV_FAIL_HOT`): bonds beyond 0.30 A are reported there, and the 0.30 A limit applies
again after eq2. No run in this work was stopped by the old limit.

### 5.5 `fix restrain` loses forces on more than one processor

With the corrected angle the restrained double bonds held at 1000 K, but two of nine cells with ester
restraints (`all`: PVAc near 870 K, PLA near 952 K) ended in the heating ramp with non-numeric
coordinates, and the unrestrained runs of the same polymers did not. The cause is in LAMMPS, not in
the restraint itself.

**The defect.** `fix restrain` computes a restraint on the processor that owns the second atom and
adds the forces of all four atoms there, in `post_force`. LAMMPS returns forces on ghost atoms to
their owners before `post_force` is called (`verlet.cpp`: `comm->reverse_comm()`, then
`modify->post_force()`), so the force on every atom of the dihedral that is a ghost atom on that
processor is lost. The forces then do not sum to zero and the restraint does work on the system.
The routine is the same in the 22 Jul 2025 Update 4 source and in the current development source.

Four atoms, one restraint, in the LAMMPS of the container (`lammps_restrain_parallel/par.sh`), force
in kcal/mol/A:

| Processors | Where the processor boundary is | Force on atom 3 | Force on atom 4 | Net force on the four atoms |
|---|---|---|---|---|
| 1 | | (0, -7.1, 13.1) | (0, 4.8, -5.8) | 0 |
| 2 | all four atoms on one side | (0, -7.1, 13.1) | (0, 4.8, -5.8) | 0 |
| 2 | between atoms 2 and 3 | 0 | 0 | (0, 9.2, -29.4) |
| 2 | between atoms 3 and 4 | (0, -7.1, 13.1) | 0 | (0, -19.3, 23.1) |

On one processor the force is the gradient of the restraint energy to 5e-5 kcal/mol/A in four
geometries (`fd.py`), so the formula is right and only the parallel bookkeeping is wrong.

**What it does to a cell.** Constant-energy runs of the built PVAc and PLA cells (300 and 396 ester
restraints, K = 15 kcal/mol, 20 ps from about 650 K, `nve.in`), change of the total energy including
the restraint energy:

| Case | PVAc (kcal/mol) | PLA (kcal/mol) |
|---|---|---|
| no restraints, 16 processors | +4.8 | -8.6 |
| no restraints, 1 processor | +2.6 | -7.5 |
| `fix restrain`, 1 processor | +8.9 | -5.9 |
| `fix restrain`, 16 processors | +2583 (665 to 800 K) | +3613 (653 to 870 K) |
| the same, restraint defined after SHAKE | +2161 | +4439 |
| the same, 0.5 fs time step | +2825 | +3882 |
| the same, no SHAKE, 0.5 fs | +2411 | +4000 |

In the production ramp the thermostat keeps the average at its set point, and because the six chains
of the dilute cell hardly exchange energy, the heat stays in the chains that receive it. Heating
ramp of eq1 (100 to 1000 K, 1 ns) with a counter for bonds that hold more than 40 kcal/mol (20 kT at
1000 K; `diag2.in`):

| | No restraints | Ester restraints, K = 5 | Ester restraints, K = 15 |
|---|---|---|---|
| PVAc: bonds above 40 kcal/mol | 0 | 1 | 200 by step 794,910 (counter full) |
| PLA: bonds above 40 kcal/mol | 0 | 0 | 82 |

Of the 200 PVAc events, 199 were in one chain, which was at 1159 K when the set point was near 590 K
and at 2696 K at the end, while four of the other five chains were near 200 K. An earlier run of the
same input ended with non-numeric coordinates at step 965,480.

Temperature of the six chains in the production runs of this work at the checkpoint after the ramp
(1000 K, step 1,070,000; `chainT_1070000.csv`), hottest chain over coldest chain:

| Runs | Cells | Hottest / coldest chain | Largest spread |
|---|---|---|---|
| no restraints (unrestrained runs, and default runs of polymers without restrained groups) | 50 | 1.04 to 1.23 | |
| `fix restrain` on double bonds (the default setting) | 12 | 1.14 to 2.26 | cis-PBD: 721 to 1631 K |
| `fix restrain` on esters or amides (`all`) | 7 | 1.81 to 13.7 | PMA: 208 to 2849 K |

So the default setting was affected as well: the restrained double bonds stayed in place (a double
bond stays near the minimum of its restraint, where the restraint force and therefore the lost force
are small; this is my reading, not a separate measurement), but the chains of a cell annealed at
different temperatures. No result from a run with `fix restrain` is used in sections 6 and 7.

**The replacement.** The same term as a dihedral of the topology (section 2.3). Four-atom test
(`topo.sh`): `dihedral_coeff T 1 15 1 180` gives 0 for cis and 30 kcal/mol for trans, `1 15 1 0` the
reverse; on two processors the forces are the same as on one and sum to zero for every way of
splitting the four atoms over the two (1|2, 2|3, 3|4). With eight built cells (`run_real2.sh`: cis-PI,
cis-PBD, trans-PBD, PA6, PET, PMMA, PLA, PVAc) the start of eq1 gives the restraint energies of the
table in section 5.2 (1.9, 0.6, 2.5, 45.4, 64.8, 3.7, 35.0 and, for PVAc, 6.9 kcal/mol); a restart read
on four processors and the eq1 data file read back both carry the terms; the remove file takes out
exactly the restraint dihedrals (cis-PI 8886 to 8610) and a second call none; and the guard stops
LAMMPS (exit code 1) on a cell read without the restraint types.

The heating ramp that failed with `fix restrain`, repeated from the built cell with the new terms
(`diag3b.in`, 16 processors, K = 15 kcal/mol; the counter is over heavy-atom bonds; `diag3b_test.txt`):

| | PVAc, no restraints | PVAc, 300 ester terms | PLA, no restraints | PLA, 396 ester terms |
|---|---|---|---|---|
| Bonds above 40 kcal/mol in the ramp | 1 (40.7 kcal/mol, step 822,098) | 0 | 0 | 0 |
| Hottest / coldest chain at the end of the ramp | 1.06 | 1.07 | 1.11 | 1.09 |
| Largest hottest / coldest chain after step 200,000 | 1.20 | 1.27 | 1.23 | 1.22 |

(With `fix restrain` the same ramp gave 200 and 82 such bonds and one chain at 2696 K.) A first
version of this test counted over all bonds and returned a constant or infinite bond energy from the
first step, with and without restraints; the cause was not followed up (the bonds to hydrogen are
switched off by SHAKE, which is my reading), and that version is not kept.

Production runs with the new terms, at the checkpoint after the ramp (1000 K, step 1,070,000;
`early4.csv`, `chainT4_1070000.csv`), from the three clusters of section 7:

| Runs | Cells | Restrained elements in their target form | Hottest / coldest chain |
|---|---|---|---|
| default setting, polymers with marked double bonds (cis-PI and cis-PBD in two spellings each, trans-PBD) | 5 | 1632 of 1632 double bonds | 1.04 to 1.21 |
| default setting, no restrained group (PIB, PS) | 2 | | 1.08, 1.08 |
| `all`, the five double-bond cells | 5 | 1632 of 1632 double bonds | 1.05 to 1.13 |
| `all`, ester cells (PMMA, PEMA, PnBA, PVAc, PLA, PMA, PMMA with meso 0.2) | 7 | 1848 of 1848 esters Z | 1.07 to 1.21 |
| `all`, PA6 | 1 | 192 of 192 amides trans | 1.11 |
| default setting, RESP cis-PBD | 1 | 360 of 360 double bonds | 1.10 |

All 21 cells are inside the range of the 50 unrestrained cells of the earlier table (1.04 to 1.23).

### 5.6 The restraint removal stopped the resumable eq2 input

All 21 restrained cells of the runs with the new terms (`def4`, `all4`, `defq4`, section 7) finished
eq1 and the cooling ramp of eq2 and then stopped at the start of the 300 K hold (step 5,000,000),
three times each, with

```
System init for delete_bonds ...
ERROR: Pair style requires a KSpace style (src/KSPACE/pair_lj_cut_coul_long.cpp:673)
Last input line: delete_bonds all dihedral ${structT0}*${structT1} remove
```

`lammps_eq2_resume.in` included the remove file right after `read_restart` and before
`kspace_style`. `delete_bonds` initializes the system, and a restart file restores the pair style
(`lj/cut/coul/long`) but not the kspace style. `lammps_eq2.in` (one LAMMPS run for all of eq2) sets
`kspace_style` first and was not affected; OSPool uses the resumable input. The LAMMPS test of
section 5.5 (`run_real2.sh`) did not catch it: it removed the terms in an eq1-style session, whose
pair style needs no kspace style, and not through the production eq2 input. The two cells without
restraints in the same runs (PIB and PS in `def4`) finished eq2, since their remove file is empty.

Fix (commit 057d64a): the remove file is included after `kspace_style`. Tested with the production
input on the end-of-ramp restart files of seven of the stopped cells (`eq2_remove.sh`,
`eq2_remove_test.txt`; four processors, 1000 steps of the hold, then a second start from the restart
just written):

| Cell | Restraint dihedrals | Dihedrals before and after the removal | Second start |
|---|---|---|---|
| cis-PI (`def4`) | 276 | 8886, 8610 | 8610, runs |
| cis-PBD (`def4`) | 360 | 9414, 9054 | 9054, runs |
| trans-PBD (`def4`) | 360 | 9414, 9054 | 9054, runs |
| PA6 (`all4`) | 192 | 10230, 10038 | 10038, runs |
| PVAc (`all4`) | 300 | 9054, 8754 | 8754, runs |
| PLA (`all4`) | 396 | 8478, 8082 | 8082, runs |
| cis-PBD, RESP (`defq4`) | 360 | 9414, 9054 | 9054, runs |

`tests/test_apg_stereo.py` now also checks that every LAMMPS input includes the remove file after a
`kspace_style` line (72 checks). The 21 cells were resubmitted with the fixed input; the pipeline
resumed each from its end-of-ramp restart (section 7).

### 5.7 Merge with `main` (momentum removal)

`main` moved on December 23 (e13ebcb: center-of-mass drift is removed in every MD stage with
`velocity all zero linear` and `fix momentum`). It changes the same places of three inputs as the
structure control (`lammps_eq1_resume.in`, `lammps_eq2.in`, `lammps_eq2_resume.in`), so `main` was
merged into this branch, with both sides kept in each place: the guard first, then the momentum
lines, and the removal still after `kspace_style`. The OSPool runs of sections 6 and 7 were made
before this merge, without the momentum removal.

Checked on the merged tree: all seven test files pass on the Mac and in the OSPool container, and
the production inputs run in LAMMPS on three cells of the OSPool runs (`merge_with_main/`,
`merged_inputs.sh`; four processors, 1000 steps after each start): eq1 from the built cell
(restraints added and checked, minimization, 20,000 steps), eq1 from the restart just written, eq2
from the eq1 data file, and the eq2 hold twice from the end-of-ramp restart. All 15 runs end with
exit code 0, and the dihedral counts are those of section 5.6:

| Cell | Built cell | With the restraint terms (eq1, eq2 ramp) | After the removal |
|---|---|---|---|
| cis-PBD (`def4`), 360 restraints | 9054 | 9414 | 9054 |
| PA6 (`all4`), 192 restraints | 10038 | 10230 | 10038 |
| PVAc (`all4`), 300 restraints | 8754 | 9054 | 8754 |

A full equilibration with the merged tree has not been run.

## 6. Anneal at 1000 K with and without restraints

Does the anneal change a structure that starts right? Every cell here was built with the structure
control and passes the build check. eq1 heats from 100 to 1000 K in 1 ns and stays at 1000 K for
1.05 ns; eq2 cools from 1000 to 300 K in 5 ns and holds 300 K for 8 ns. "Unrestrained" is the run
with `ADEPT_STRUCTURE_RESTRAIN=off` (`off`) and the cells of the default-setting runs whose polymer
has no restrained group (`def`, `def2`, `defq`, and PIB and PS of `def4`). "Restrained" is the runs
with the new terms only (`def4`, `all4`, `defq4`); runs made with `fix restrain` are left out
(section 5.5). Numbers: `structure_control_summary.csv`, `structure_control_tables.md`,
`anneal_numbers.txt` in the output folder.

**Double bonds** (cis or trans, compared with the built cell):

| Polymer | Setting | Built | After eq1 | After eq2 |
|---|---|---|---|---|
| cis-PI | unrestrained | 276 cis | 275 cis, 1 trans | 275 cis, 1 trans (check fails) |
| cis-PI, second spelling | unrestrained | 276 cis | 276 cis | 276 cis |
| cis-PBD | unrestrained | 360 cis | 360 cis | 360 cis |
| cis-PBD, second spelling | unrestrained | 360 cis | 360 cis | 360 cis |
| trans-PBD | unrestrained | 360 trans | 360 trans | 360 trans |
| the same five | restrained, default setting (`def4`) | 1632 | 1632 of 1632 unchanged | 1632 of 1632 unchanged |
| the same five | restrained, `all` (`all4`) | 1632 | 1632 of 1632 unchanged | 1632 of 1632 unchanged |
| cis-PI and cis-PBD, RESP | restrained, default setting (`defq4`) | 636 | 636 of 636 unchanged | cis-PI 276 of 276 unchanged; cis-PBD still in its hold |

Without restraints 1 of 1632 double bonds changed, in eq1, and stayed changed. So the anneal does
isomerize double bonds, rarely (one of five cells here). With restraints 0 of 3900 changed in eq1
and 0 of 3540 after eq2 (11 of the 12 cells; RESP cis-PBD was still in its hold).

**Stereocenters.** None inverted in any cell, restrained or not: 0 of 11,382 centers in 37 cells
after eq1 and 0 of 11,382 in the same 37 cells after eq2. No restraint is needed for them.

**Secondary amides (PA6, 192 per cell):**

| Charges | Setting | Built | After eq1 (1000 K) | After eq2 (300 K) |
|---|---|---|---|---|
| Gasteiger | unrestrained (`off`) | 0 cis | 1 cis | 1 cis (0.5%, passes) |
| Gasteiger | unrestrained (`def`) | 0 cis | 1 cis | 0 cis |
| RESP | unrestrained (`defq`) | 0 cis | 3 cis | 7 cis (3.6%, **check fails**; limit 2%) |
| Gasteiger | restrained, `all` (`all4`) | 0 cis | 0 cis | 0 cis |

The anneal turns amides cis and they do not all turn back on cooling; eq2 starts at 1000 K again,
which is why the RESP cell has more cis amides after eq2 than after eq1. With the default setting a
polyamide cell can therefore end with more cis amides than the 2% limit. The amide restraint of
`all` prevents it: 0 of 192 cis after eq1 and after eq2 in the one cell run with it (Gasteiger
charges; PA6 with RESP charges was not run with `all`).

**Esters:**

| Setting | Cells | Not Z after eq1 (1000 K) | Not Z after eq2 (300 K) |
|---|---|---|---|
| unrestrained | 17 (PMMA, PEMA, PnBA, PVAc, PLA, PET, PMA; 4728 esters) | 89 (1.9%); 0 to 7.0% per cell (PVAc 21 and 13 of 300) | 0 of 4728 |
| restrained, `all` (`all4`) | 8 (2166 esters) | 0 of 2166 | 0 of 2166 |

Esters open at 1000 K and all return to Z on cooling, so an ester restraint changes the path and not
the equilibrated cell.

**Carbonates (PC, 204 torsions per cell, never restrained):** 48 to 63 not Z after eq1 (24 to 31%)
and 49 and 52 after eq2 (24 and 25%) in the two cells that finished eq2. This is the population of
the force field (section 5.3).

**Rings and bonds.** No bond passes through a ring in any cell with rings (19 after eq1, 18 after
eq2).
The largest distance of a bond from its force-field length is 0.32 A after eq1 (one PIB cell;
reported, section 5.4) and 0.20 A after eq2 (limit 0.30 A). No cell has a contact below 0.9 A.

**The removal, and density.** In every restrained cell that finished eq2 the data file after eq2 is
at step 13,000,000 and has exactly as many dihedrals fewer than the eq1 data file as the cell had
restraints (`hold_check.txt`; cis-PI 8886 and 8610, cis-PBD 9414 and 9054, PA6 10230 and 10038), with
two unused dihedral types left. The density after eq2 of the 19 restrained Gasteiger cells differs
from the mean of the unrestrained runs of the same polymer by -1.6% to +2.3% (PEMA and PMMA under
`all`; 15 of the 19 within 0.5%, 9 above and 10 below). Two unrestrained runs of one polymer differ
by 0.0 to 1.9% (nine polymers). These are single cells, so this says only that no effect of the
restraints on density stands out from the cell-to-cell scatter.

## 7. Final round with the standing check

Full pipeline runs on OSPool (build, eq1, eq2, with `structure_gate` after each), 600 atoms per
chain, six chains, 16 processors. The standing check ran inside the jobs of every run but `off`; the
table is the check repeated on the collected structures with the final code (`collect_all.sh`).

| Run | Code | Setting | Cells built / pass | eq1 cells / pass | eq2 cells / pass |
|---|---|---|---|---|---|
| `off` | growth with dynamics, before the standing check existed | no restraints | 28 / 28 | 27 / 26 | 26 / 25 |
| `def` | 9725c8a | default; cells without restrained groups | 25 / 25 | 24 / 24 | 23 / 23 |
| `def2` | cd50b87 (final carbonate rule) | default; PC | 1 / 1 | 1 / 1 | 1 / 1 |
| `defq` | 9725c8a | default, RESP; PS, PLA, PA6 | 3 / 3 | 3 / 3 | 3 / 2 |
| `def4` | afde0ff, hold with 057d64a | default; five double-bond cells, PIB, PS | 7 / 7 | 7 / 7 | 7 / 7 |
| `all4` | afde0ff, hold with 057d64a | `all`; five double-bond cells, eight ester cells, PA6 | 14 / 14 | 14 / 14 | 14 / 14 |
| `defq4` | afde0ff, hold with 057d64a | default, RESP; cis-PI, cis-PBD | 2 / 2 | 2 / 2 | 1 / 1 (cis-PI); cis-PBD still in its hold |

**The two cis polymers.** 100% cis as built and after eq1 in every run with the new terms, and 100% cis after eq2 in the nine cells that finished: cis-PI 276 of 276 in five cells (two SMILES spellings with Gasteiger charges in the default setting, `def4`, and in `all4`; RESP charges in the default setting, `defq4`) and cis-PBD 360 of 360 in four (the same Gasteiger cells). The RESP cis-PBD cell was evicted twice by OSPool and was still in its hold when this was written. trans-PBD stays 360 of 360 trans in both settings. The standing check passed inside each finished job after the build, after eq1 and after eq2.

**The other 19 polymers of the test bed** (default setting, Gasteiger charges; no restrained group,
so the restraint mechanism does not touch them):

| Result | Polymers |
|---|---|
| Build, eq1 and eq2 pass (18) | PIB, aPP, PS, PMMA, PEMA, PnBA, PVC, PVAc, PCTFE, PPOX, PPE, PLA, PET, PA6, PSF, PEI, PE (`def`); PC (`def2`) |
| Build passes, no equilibrated cell (1) | PDMS: LAMMPS cannot read the cell (below) |

Also passing all three stages in `def`: PMA, PES, PEO, isotactic PP, syndiotactic PS, PMMA with meso
probability 0.2. With RESP charges (`defq`): PS and PLA pass all three stages; PA6 fails after eq2.

**Every failed check and every run that ended early:**

| Run, cell | What happened | Reading |
|---|---|---|
| `off`, cis-PI | fails after eq1 and eq2: 1 of 276 double bonds trans | the unrestrained anneal isomerized it (section 6); the check caught it |
| `defq`, PA6 (RESP) | fails after eq2: 7 of 192 amides cis (3.6%) | a real result of the default setting: amides are not restrained in it (section 6) |
| `off`, PCTFE and PEI | no cell: the chain differed from the plan (PCTFE), a bond through a ring (PEI) | built with growth dynamics, before the fix of section 5.1; both build and pass all stages in `def` |
| `off` and `def`, PDMS | eq1 stops in `read_data`: "Expected integer parameter instead of '0.111111'" | the Dreiding fallback cell has dihedral coefficients that `dihedral_style fourier` cannot read; not from this work, and not fixed here |
| `off`, PE | eq1 passes; the job was held by OSPool in eq2 after 40 hours (59.7 hours on one node) | a stalled or slow node (my reading; the log of a held job is not returned); PE finished and passed in `def` |
| `def`, PC | stopped after eq1 by the first form of the carbonate rule | section 5.3; rerun as `def2`, passes |
| `def`, cis-PI and cis-PBD; `def3`, `all3`, `defq3` | made with `fix restrain` | sections 5.2 and 5.5; not used |
| `def4`, `all4`, `defq4`, the 21 restrained cells | stopped at the start of the eq2 hold | section 5.6; resumed December 22 with the fixed input; 20 of 21 finished the hold and pass after eq2; RESP cis-PBD was still running. OSPool evicted 9 of the jobs (18 evictions); the pipeline resumed each |

One oddity that does not change a verdict: for the RESP PA6 cell the data file after eq2 is at step
13,000,000, but the eq2 log, the density file and the progress file in the output end at step
10,000,000. The job was evicted twice near its end. My reading is that the checkpoint of step
10,000,000 was restored over the newer files of the finished run (the seed step copies only files
that are missing); this is checkpoint handling of the pipeline, not of the structure control.

## 8. Limitations

- **One chain per cell.** The six chains of a cell are rigid copies of one grown chain (this was so
  before, and is not changed here). They share one tacticity sequence; different sequences come
  only from replicas.
- **Tacticity is a Bernoulli sequence** with one meso probability. Longer-range statistics, and
  head-to-head or tail-to-tail defects, cannot be asked for. The atactic default of 0.5 is a
  definition, not what a given polymerization makes (radical PMMA is syndiotactic-rich); a
  polymer-specific value goes in `tacticity.csv`.
- **Dimer structures come from RDKit** (ETKDG and MMFF). If RDKit cannot embed the dimer, or no
  embedded structure has the planned configuration, growth is not controlled: the chain is built
  as before and the log says so; the checks still run on it.
- **Restraints act only while the cell is hot** (eq1, and eq2 to the end of the ramp). Later
  property stages run without them. A stage that heats well above the Tg scan range would need
  them again; the standing check does not run after the property stages.
- **The restraints are part of the topology while they are on.** `<pid>_eq1.data`, the eq1 restart
  files and the eq2 restart files up to the end of the ramp hold the restraint dihedrals, and their
  energy is in `edihed`. After the removal the equilibrated files of a restrained polymer still
  list two more dihedral types than the built cell (coefficients present, no dihedral uses them).
  A tool that reads the number of dihedral types from the built cell and applies it to the
  equilibrated one would be off by two; nothing in the pipeline does.
- **The restraint setting has to be the same for the build, eq1 and eq2 of a run.** A cell built
  with restraints and continued with `ADEPT_STRUCTURE_RESTRAIN=off` (or the reverse) stops at the
  guard. A cell built with a tree up to a8fe67e has a restraint file in the `fix restrain` form;
  LAMMPS stops with a message and the cell has to be built again.
- **Only 0 and 180 degrees can be held** (cis or trans, Z or E). That covers every element the
  check knows; a restraint at another angle would need a third dihedral type.
- **Carbonates, carbamates and ureas are not restrained** and their Z/E populations are those of
  the force field (10 to 23% E in carbonates after equilibration, step 1 report). They are reported
  and do not fail a run unless a limit is set.
- **The offline tests cannot test the LAMMPS angle convention.** They compute the restraint energy
  with the measured LAMMPS form. The test against LAMMPS itself is the check file at the start of
  every eq1, and the record in section 5.2.
- **Ring bonds, C=N and N=N bonds, and atropisomers are not checked.**
- **The check needs one repeat-unit SMILES per PID** (homopolymers). Without it only bonds through
  rings and the sanity limits are checked, and the result says PARTIAL.
- **Build-time contacts.** A unit is sometimes placed with a contact between 0.8 and 1.7 A when no
  clear place exists; the minimization that follows removes it, and the finished chain is checked.

## 9. Test log

| Date | What | Code | Machine | Raw output |
|---|---|---|---|---|
| December 6 | builds of 30 Gasteiger and 5 RESP cells, with growth dynamics and with minimization only | 81e4d01 to 9725c8a | OSPool, container `adept-v4.sqsh` | `structure_control_tables.md` (Builds) |
| December 6 | angle convention of `fix restrain dihedral` | d6db752 | ap40, container | `lammps_restraint_convention/` |
| December 6 to 7 | `fix restrain` in parallel: four-atom forces, energy drift, hot bonds, chain temperatures | a8fe67e | ap40 and OSPool, container | `lammps_restrain_parallel/` (`par.sh`, `fd.py`, `nve.*`, `diag2.*`, `chainT_1070000.csv`) |
| December 7 | restraints as dihedral terms: four atoms, eight built cells, heating ramp of PVAc and PLA | afde0ff | ap40 and OSPool, container | `topo.sh`, `run_real2.sh`, `diag3b.*` in the same folder |
| December 6 to 8 | full runs `off`, `def`, `def2`, `defq` (unrestrained cells) | growth with dynamics; 9725c8a; cd50b87 | OSPool, clusters 16248459, 16248474, 16248520, 16248475 | `structure_control_summary.csv`, `structure_control_tables.md`, `anneal_numbers.txt` |
| December 7 to 8 | full runs `def4`, `all4`, `defq4` with the new terms, to the end of the eq2 ramp | afde0ff | OSPool, clusters 16248823, 16248824, 16248825 | the same files; `early4.csv`, `chainT4_1070000.csv` |
| December 22 | results collected (the work was interrupted from December 7 to 22); removal defect found and fixed | 057d64a | ap40, container | `eq2_remove.sh`, `eq2_remove_test.txt` |
| December 22 to 23 | 300 K hold of the 21 restrained cells, resumed from the end-of-ramp restart | afde0ff with `lammps_eq2_resume.in` of 057d64a | OSPool, clusters 16279165, 16279166, 16279167 | `hold_check.txt`; `structure_control_summary.csv`, `structure_control_tables.md`, `anneal_numbers.txt` (collected December 24) |
| December 22 | all seven test files | 057d64a | Mac (Python 3, no LAMMPS) and OSPool container (Python 3.10.20, RDKit 2026.03.5, NumPy 2.2.6) | `test_output_mac_*.txt`, `test_output_container_*.txt` |
| December 24 | merge with `main` e13ebcb: all seven test files; production eq1 and eq2 inputs in LAMMPS on three cells | the merge commit | Mac, OSPool container, ap40 (container) | `merge_with_main/` |

The collection scripts are in `collection_scripts/` (`collect_all.sh` copies the structures of every
run and repeats the check; `structure_tables.py` and `anneal_numbers.py` make the tables; `hold_check.sh` and `dens_compare.sh`
write `hold_check.txt`). The run
folders are on ap40 under `~/ADEPT2_an`, `~/ADEPT2_fin`, `~/ADEPT2_fin2`, `~/ADEPT2_fin4`.
