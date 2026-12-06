# Stand-ins for testing the structure builders without the container

`run_real_apg.py` runs the real `1.AmorphousGeneration/APG_gas.py`, `APG_qm.py` or `APG_resp.py`
on a machine that has no pysimm, RDKit, Psi4 or LAMMPS. The script text is executed unchanged,
with two substitutions:

- `pysimm` and `rdkit` are the small fake packages in this folder (a "molecule" is eight atoms;
  the cell packing draws from Python's `random` and writes the numbers it drew into the structure
  file, so a test can tell from the file whether the seed reached the generator);
- the functions of the script that need real chemistry (reading a MOL file with RDKit, the Psi4
  charge fit, ...) are replaced by one-line stand-ins, listed in `OVERRIDES` in `run_real_apg.py`.

Everything else is the real code: the seed call, the charge bookkeeping (`apply_charges_safe`),
the force-field choice, the builder record and the SUCCESS/FAIL markers. Used by
`tests/test_pipeline_glue.sh`.

Switches (environment variables, for tests only):

- `FAKE_CHARGE_FAIL=1`  every charge assignment raises, as when Gasteiger parameters are missing
- `FAKE_QM_FAIL=1`      the RESP/ESP fit returns nothing
- `FAKE_GAFF2_FAIL=1`   GAFF2 typing raises, so the builder falls back to Dreiding
