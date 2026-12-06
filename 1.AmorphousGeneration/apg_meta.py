"""Seeding and bookkeeping for the structure builders (APG_gas.py, APG_qm.py). ADEPT2 phase 1.

apply_seed()            seed Python's and NumPy's generators from $ADEPT_SEED (set by Files/config.sh
                        from the replica map). pysimm draws every random number of the chain walk,
                        the cell packing and its LAMMPS velocity seeds from Python's `random`, so
                        this fixes the build. Without ADEPT_SEED nothing is seeded, as before.
seed_etkdg(params)      give the RDKit conformer embedding the same seed.
note_forcefield(...)    remember which force field was actually applied at a build stage.
write_builder_meta(...) write <PID>_builder_meta.json next to the built structure. The analysis
                        scripts copy force_field_used and seed_applied into every result file.

No pysimm import here, so the module can be tested without the container.
"""
import json
import os
import random

SEED = None
_FF = {}


def apply_seed(env=None):
    """Returns the integer seed applied, or None when ADEPT_SEED is unset or not a positive integer."""
    global SEED
    raw = str((os.environ if env is None else env).get("ADEPT_SEED", "")).strip()
    SEED = None
    if raw.isdigit() and int(raw) > 0:
        SEED = int(raw)
        random.seed(SEED)
        try:
            import numpy as np
            np.random.seed(SEED % (2 ** 32))
        except ImportError:
            pass
        print(f"[INFO] builder seeded with ADEPT_SEED={SEED}")
    elif raw:
        print(f"[WARN] ADEPT_SEED='{raw}' is not a positive integer; builder left unseeded")
    return SEED


def seed_etkdg(params):
    if SEED is not None:
        params.randomSeed = SEED % 2147483647
    return params


def note_forcefield(stage, name):
    _FF[str(stage)] = str(name).lower()


def forcefield_used():
    """One name when every stage used the same force field, else the names joined by '+'."""
    names = sorted(set(_FF.values()))
    return "+".join(names)


def write_builder_meta(pid, directory="."):
    rec = {"pid": pid, "force_field_used": forcefield_used(), "force_field_by_stage": dict(_FF),
           "seed_applied": "" if SEED is None else str(SEED)}
    path = os.path.join(directory, f"{pid}_builder_meta.json")
    with open(path + ".tmp", "w") as fh:
        json.dump(rec, fh)
        fh.write("\n")
    os.replace(path + ".tmp", path)
    return path
