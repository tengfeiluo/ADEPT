# Stand-ins for testing the structure builders without the container

`run_real_apg.py` runs the real `1.AmorphousGeneration/APG_gas.py`, `APG_qm.py` or `APG_resp.py`
on a machine that has no pysimm, RDKit, Psi4 or LAMMPS. The script text is executed unchanged,
with two substitutions:

- `pysimm` and `rdkit` are the small fake packages in this folder (a "molecule" is eight atoms;
  the cell packing draws from Python's `random` and writes the numbers it drew into the structure
  file, so a test can tell from the file whether the seed reached the generator);
- the functions of the script that need real chemistry (reading a MOL file with RDKit, the Psi4
  charge fit, ...) are replaced by short stand-ins (the fake fit gives neutral charges from a generator
  of its own, seeded with `ADEPT_SEED`, so they change with the seed, as real fits change from run to run), listed in `OVERRIDES` in `run_real_apg.py`.

Everything else is the real code: the seed call, the charge bookkeeping (`apply_charges_safe`),
the force-field choice, the builder record and the SUCCESS/FAIL markers. Used by
`tests/test_pipeline_glue.sh`.

Switches (environment variables, for tests only):

- `FAKE_CHARGE_FAIL=1`  every charge assignment raises, as when Gasteiger parameters are missing
- `FAKE_QM_FAIL=1`      the RESP/ESP fit returns nothing
- `FAKE_QM_BAD_SUM=1`   the RESP/ESP fit returns charges that do not sum to zero
- `FAKE_QM_LOG=<file>`  one line is appended to the file for every RESP/ESP fit (to count QM runs)
- `FAKE_QM_EXIT85_ONCE=<file>`  the first RESP/ESP fit writes the file and exits with code 85, as the real fit does for a self-checkpoint; later fits run
- `FAKE_GAFF2_FAIL=1`   GAFF2 typing raises, so the builder falls back to Dreiding
