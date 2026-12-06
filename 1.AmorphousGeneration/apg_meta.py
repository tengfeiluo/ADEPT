"""Seeding and bookkeeping for the structure builders (APG_gas.py, APG_qm.py, APG_resp.py). ADEPT2 phase 1.

apply_seed()            seed Python's and NumPy's generators from $ADEPT_SEED (set by Files/config.sh
                        from the replica map). The seed makes replicas independent: another seed
                        gives another build. It is not a promise of the same structure again:
                        builds with the same seed on two machines were not identical (see
                        docs/verification/00_common_statistics.md), and the same seed twice on one
                        machine has not been compared. Without ADEPT_SEED nothing is seeded, as before.
seed_etkdg(params)      give the RDKit conformer embedding the same seed.
note_forcefield(...)    remember which force field was actually applied at a build stage.
note_charges(...)       remember which charge scheme was actually applied at a build stage.
write_builder_meta(...) write <PID>_builder_meta.json next to the built structure. The analysis
                        scripts copy force_field_used, charge_method_applied and seed_applied into
                        every result file.

Builder record, keys:
  force_field_used        one name, or the names joined by '+' when the stages differ
  force_field_by_stage    stage -> name
  charge_method_applied   the scheme whose charges the written structure carries, lower case:
                          "rdkit_gasteiger", "gasteiger", "zero" (also after a fallback to zero
                          charges), "resp", "esp"; "" when the builder did not say
  charge_by_stage         stage -> scheme applied there
  seed_applied            the seed as text, "" when the build was not seeded

No pysimm import here, so the module can be tested without the container.
"""
import json
import os
import random

SEED = None
_FF = {}
_CHARGES = []   # (stage, scheme) in the order the stages ran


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


def note_charges(stage, name):
    """Remember the charge scheme really applied at a build stage: what apply_charges_safe returned
    (so a fallback is recorded as 'zero'), or the QM scheme of a RESP/ESP fit."""
    _CHARGES.append((str(stage), str(name or "").strip().lower()))


def charge_method_applied():
    """The scheme of the last stage noted. The builders assign the charges of the whole chain at
    their last charge stage, so this is what the written structure carries. "" when nothing was noted."""
    return _CHARGES[-1][1] if _CHARGES else ""


def write_builder_meta(pid, directory="."):
    rec = {"pid": pid, "force_field_used": forcefield_used(), "force_field_by_stage": dict(_FF),
           "charge_method_applied": charge_method_applied(), "charge_by_stage": dict(_CHARGES),
           "seed_applied": "" if SEED is None else str(SEED)}
    path = os.path.join(directory, f"{pid}_builder_meta.json")
    with open(path + ".tmp", "w") as fh:
        json.dump(rec, fh)
        fh.write("\n")
    os.replace(path + ".tmp", path)
    return path
