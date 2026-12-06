"""Shared QM charges for the replicas of one polymer (APG_qm.py). ADEPT2.

Why: a RESP/ESP fit is not repeatable from run to run. Two builds of the same repeat unit gave
backbone charges that differ by about 0.04 e (build test of December 6, 2026), because each build
fits on its own conformer. Five replicas that each fit their own charges would then differ in the
force field, not only in the starting structure. The remedy is to fit once per polymer and let
every replica read that fit.

How it is used:
  1. One build per polymer without ADEPT_CHARGES_FROM. APG_qm.py fits the charges as before and
     writes <PID>_monomer_charges.json next to the built structure (it always writes this file).
  2. Collect the files into one folder:
         python 1.AmorphousGeneration/apg_charges.py collect <folder with the fit runs> <charges folder>
  3. Build the replicas with ADEPT_CHARGES_FROM=<charges folder> (or one file). APG_qm.py then
     reads <BASE_PID>_monomer_charges.json (BASE_PID from the replica map, else the PID itself)
     and runs no QM. A replica keeps its own seeded RDKit conformer as the starting geometry of
     the repeat unit (the QM-optimized geometry of the fit is stored in the file for the record
     but is not used, so the replicas stay independent builds).

When ADEPT_CHARGES_FROM is set, a missing or unsuitable file stops the build. It never falls back
to a new fit, because a silent fallback would bring back the problem this module removes.

The file (schema adept2-monomer-charges-1), one per polymer:
  smiles       the polymer SMILES of SMILES.csv the charges belong to (compared as text)
  scheme       RESP or ESP
  elements     element of every atom of the H-capped repeat unit, in the builder's atom order
  charges      fitted charge of every atom, same order, in e (cap hydrogens included)
  source       "fit" (this build ran the QM fit) or "file" (this build read the charges)
  fit_pid, fit_seed, qm, geometry_xyz, code_commit, written, source_file, source_sha256: provenance

The atom order follows from the SMILES text (RDKit adds the hydrogens in a fixed order), so a file
is valid only for the same SMILES text. load() checks the SMILES, the scheme, the elements atom by
atom, and that the charges are finite and sum to zero.

No pysimm, RDKit or NumPy import here, so the module runs anywhere (tests, the access point).
"""
import hashlib
import json
import math
import os
import sys
import time

SCHEMA = "adept2-monomer-charges-1"
SUFFIX = "_monomer_charges.json"
SUM_TOL = 1e-4          # e; a RESP/ESP fit constrains the total charge of the neutral capped unit
ENV_FROM = "ADEPT_CHARGES_FROM"


class ChargeFileError(RuntimeError):
    """A charge file was asked for but cannot be used. The build must stop."""


def file_name(pid):
    return f"{pid}{SUFFIX}"


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve(spec, root=".", pid="", base_pid=""):
    """Path of the charge file to read, or "" when spec is empty (fit as before).

    spec is the value of ADEPT_CHARGES_FROM: a file, or a folder that holds
    <BASE_PID>_monomer_charges.json (looked for first) or <PID>_monomer_charges.json. A relative
    spec is taken from root (the folder that holds 1.AmorphousGeneration). Anything that was asked
    for and is not there raises ChargeFileError."""
    spec = str(spec or "").strip()
    if not spec:
        return ""
    path = spec if os.path.isabs(spec) else os.path.join(root, spec)
    if os.path.isfile(path):
        return os.path.abspath(path)
    if os.path.isdir(path):
        tried = []
        for key in (base_pid, pid):
            key = str(key or "").strip()
            if not key:
                continue
            cand = os.path.join(path, file_name(key))
            if cand not in tried:
                tried.append(cand)
            if os.path.isfile(cand):
                return os.path.abspath(cand)
        raise ChargeFileError(f"{ENV_FROM}={spec}: no charge file for this polymer (looked for "
                              f"{', '.join(os.path.basename(t) for t in tried) or 'nothing: no PID given'} in {path})")
    raise ChargeFileError(f"{ENV_FROM}={spec}: {path} is neither a file nor a folder")


def _check_numbers(charges, where):
    out = []
    for i, q in enumerate(charges):
        if isinstance(q, bool) or not isinstance(q, (int, float)) or not math.isfinite(q):
            raise ChargeFileError(f"{where}: charge of atom {i + 1} is not a finite number ({q!r})")
        out.append(float(q))
    total = math.fsum(out)
    if abs(total) > SUM_TOL:
        raise ChargeFileError(f"{where}: the charges sum to {total:+.6f} e, not zero (tolerance {SUM_TOL} e)")
    return out


def save(path, smiles, scheme, elements, charges, source, fit_pid="", fit_seed="", qm=None,
         geometry=None, source_file="", source_sha256="", code_commit=None):
    """Write a charge file (atomically). Returns the record. Raises ChargeFileError when the
    charges are not usable (wrong count, not finite, not neutral), so a bad fit is not passed on."""
    elements = [str(e) for e in elements]
    if len(charges) != len(elements):
        raise ChargeFileError(f"{path}: {len(charges)} charges for {len(elements)} atoms")
    if source not in ("fit", "file"):
        raise ValueError(f"source must be 'fit' or 'file', not {source!r}")
    rec = {
        "schema": SCHEMA,
        "smiles": str(smiles or "").strip(),
        "scheme": str(scheme).upper(),
        "n_atoms": len(elements),
        "elements": elements,
        "charges": _check_numbers(list(charges), str(path)),
        "source": source,
        "fit_pid": str(fit_pid or ""),
        "fit_seed": str(fit_seed or ""),
        "qm": dict(qm or {}),
        "geometry_xyz": [[float(v) for v in xyz] for xyz in (geometry or [])],
        "source_file": str(source_file or ""),
        "source_sha256": str(source_sha256 or ""),
        "code_commit": os.environ.get("ADEPT_CODE_COMMIT", "") if code_commit is None else str(code_commit),
        "written": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    tmp = f"{path}.tmp"
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=1)
        fh.write("\n")
    os.replace(tmp, path)
    return rec


def read(path):
    """The record of a charge file, with its own consistency checked (not yet against a molecule)."""
    try:
        with open(path) as fh:
            rec = json.load(fh)
    except (OSError, ValueError) as exc:
        raise ChargeFileError(f"{path}: cannot be read as a charge file ({exc})")
    if not isinstance(rec, dict) or rec.get("schema") != SCHEMA:
        raise ChargeFileError(f"{path}: not a charge file of schema {SCHEMA}")
    for key in ("smiles", "scheme", "elements", "charges"):
        if key not in rec:
            raise ChargeFileError(f"{path}: key '{key}' is missing")
    if not isinstance(rec["elements"], list) or not isinstance(rec["charges"], list):
        raise ChargeFileError(f"{path}: 'elements' and 'charges' must be lists")
    if len(rec["elements"]) != len(rec["charges"]) or not rec["charges"]:
        raise ChargeFileError(f"{path}: {len(rec['charges'])} charges for {len(rec['elements'])} elements")
    rec["charges"] = _check_numbers(rec["charges"], str(path))
    return rec


def load(path, smiles, scheme, elements):
    """The record of a charge file after checking that it belongs to this molecule: same SMILES
    text, same scheme, same elements atom by atom. Raises ChargeFileError otherwise."""
    rec = read(path)
    smiles = str(smiles or "").strip()
    if not smiles:
        raise ChargeFileError(f"{path}: the SMILES of this build is unknown, so the file cannot be checked against it")
    if str(rec["smiles"]).strip() != smiles:
        raise ChargeFileError(f"{path}: fitted for SMILES '{rec['smiles']}', this build is '{smiles}' "
                              "(the atom order follows the SMILES text, so the text must be identical)")
    if str(rec["scheme"]).upper() != str(scheme).upper():
        raise ChargeFileError(f"{path}: holds {rec['scheme']} charges, this build asks for {str(scheme).upper()}")
    elements = [str(e) for e in elements]
    if len(elements) != len(rec["elements"]):
        raise ChargeFileError(f"{path}: {len(rec['elements'])} atoms in the file, {len(elements)} in this repeat unit")
    for i, (a, b) in enumerate(zip(rec["elements"], elements)):
        if str(a) != b:
            raise ChargeFileError(f"{path}: atom {i + 1} is {a} in the file and {b} in this repeat unit")
    return rec


def max_abs_difference(a, b):
    """Largest charge difference between two records of the same molecule, in e."""
    if a["elements"] != b["elements"]:
        raise ChargeFileError("the two charge sets are not for the same atoms")
    return max(abs(x - y) for x, y in zip(a["charges"], b["charges"]))


def collect(src, dst):
    """Copy every fitted charge file (source = fit) found under src into dst as
    <fit_pid>_monomer_charges.json. Two fits of one polymer are an error (the point is one fit per
    polymer). Returns the list of (pid, destination path)."""
    found = {}
    for folder, _dirs, files in os.walk(src):
        for name in sorted(files):
            if not name.endswith(SUFFIX):
                continue
            path = os.path.join(folder, name)
            rec = read(path)
            if rec.get("source") != "fit":
                continue
            pid = rec.get("fit_pid") or name[:-len(SUFFIX)]
            if pid in found and sha256_of(found[pid]) != sha256_of(path):
                raise ChargeFileError(f"two different fits for {pid}: {found[pid]} and {path}")
            found.setdefault(pid, path)
    if not found:
        raise ChargeFileError(f"no fitted charge file (*{SUFFIX}, source = fit) under {src}")
    os.makedirs(dst, exist_ok=True)
    out = []
    for pid in sorted(found):
        target = os.path.join(dst, file_name(pid))
        if os.path.exists(target) and sha256_of(target) != sha256_of(found[pid]):
            raise ChargeFileError(f"{target} exists and differs from {found[pid]}; remove it first if the new fit is wanted")
        with open(found[pid], "rb") as fi, open(target + ".tmp", "wb") as fo:
            fo.write(fi.read())
        os.replace(target + ".tmp", target)
        out.append((pid, target))
    return out


def _main(argv):
    if len(argv) == 4 and argv[1] == "collect":
        for pid, target in collect(argv[2], argv[3]):
            rec = read(target)
            print(f"{pid}: {rec['scheme']} {rec['n_atoms'] if 'n_atoms' in rec else len(rec['charges'])} atoms, "
                  f"SMILES {rec['smiles']} -> {target}")
        return 0
    if len(argv) == 3 and argv[1] == "show":
        rec = read(argv[2])
        print(f"{argv[2]}: {rec['scheme']}, source {rec.get('source', '')}, fit PID {rec.get('fit_pid', '')}, SMILES {rec['smiles']}")
        for i, (e, q) in enumerate(zip(rec["elements"], rec["charges"])):
            print(f"{i + 1:4d} {e:2s} {q:+.6f}")
        return 0
    if len(argv) == 4 and argv[1] == "compare":
        a, b = read(argv[2]), read(argv[3])
        print(f"largest charge difference: {max_abs_difference(a, b):.6f} e")
        return 0
    print("usage: apg_charges.py collect <folder with fit runs> <charges folder>\n"
          "       apg_charges.py show <charge file>\n"
          "       apg_charges.py compare <charge file> <charge file>")
    return 2


if __name__ == "__main__":
    try:
        sys.exit(_main(sys.argv))
    except ChargeFileError as exc:
        print(f"[ERROR] {exc}")
        sys.exit(1)
