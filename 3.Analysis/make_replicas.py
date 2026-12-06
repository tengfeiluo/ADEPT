#!/usr/bin/env python3
"""Expand a SMILES list into N independent replicas of every polymer.

Usage: make_replicas.py BASE_LIST.csv N [--out SMILES.csv] [--map replicas.csv]
                        [--force] [--allow-replica-names]

Reads  BASE_LIST.csv   PID,SMILES with one row per polymer (the base list)
Writes --out   PID,SMILES with N rows per input polymer; replica k of <PID> is named <PID>R<k>
       --map   PID,BASE_PID,REPLICA,SEED; read by Files/config.sh (seed and labels of every run)
               and by collect_results.py (grouping of the replicas)

The pipeline reads its polymer list from SMILES.csv and from no other file, so that is the
default for --out. Keep the base list under another name and run, in the repository folder:
    mv SMILES.csv SMILES_base.csv
    python 3.Analysis/make_replicas.py SMILES_base.csv 5
    bash Files/prepare_submit.sh
Each row of --out is then built and simulated separately.

SEED is fixed by (BASE_PID, k), so the list can be regenerated and the seeds of the replicas
that remain do not change. Files/config.sh exports the seed as ADEPT_SEED and the structure
builder seeds its random numbers with it (1.AmorphousGeneration/apg_meta.py), so the replicas
are independent builds. The seed is not a promise of the same structure: the same seed on two
machines did not give identical structures (see docs/verification). The LAMMPS thermostat seeds
in 2.Simulations are the same for every replica.

Refused, with a one-line message and exit status 1:
  - a row without a SMILES (a PID alone on a line, or an empty SMILES field);
  - a duplicate PID;
  - a list that is already expanded: a PID of the form <name>R<number>, the form given to
    replicas. Expanding twice would write P1R1R1, ... with P1R1 as the base polymer, and the
    collector would then treat the replicas of one polymer as different polymers. Pass
    --allow-replica-names when base polymers really are named like that;
  - --out or --map equal to the input file;
  - an existing --out that is neither a replica list (every PID of the form <name>R<number>)
    nor empty: it would be overwritten. Pass --force to overwrite it anyway.
An existing --map is replaced (a note says how many rows it had); running the script again with
the same arguments writes the same two files.
"""
import argparse
import csv
import hashlib
import re
import sys
from pathlib import Path

REPLICA_NAME = re.compile(r"^.+R[1-9][0-9]*$")


def seed_for(base, k):
    return int(hashlib.sha256(f"{base}:{k}".encode()).hexdigest()[:8], 16) % 2147483647 + 1


def stop(msg):
    sys.exit(f"[ERROR] {msg}")


def read_list(path):
    """[(PID, SMILES, line number)] of a PID,SMILES file. PIDs are kept as exact text."""
    try:
        fh = open(path, newline="", encoding="utf-8-sig")
    except OSError as exc:
        stop(f"{path} cannot be read ({exc.__class__.__name__})")
    with fh:
        rdr = csv.DictReader(fh)
        low = {(k or "").strip().lower(): k for k in (rdr.fieldnames or [])}
        if "pid" not in low or "smiles" not in low:
            stop(f"{path} needs the columns PID and SMILES in its first line")
        rows = []
        for r in rdr:
            pid = (r[low["pid"]] or "").strip()
            smiles = (r[low["smiles"]] or "").strip()
            if not pid and not smiles:
                continue                      # blank line
            if not pid:
                stop(f"{path}, line {rdr.line_num}: a SMILES without a PID")
            if not smiles:
                stop(f"{path}, line {rdr.line_num}: PID {pid} has no SMILES")
            rows.append((pid, smiles, rdr.line_num))
    return rows


def existing_pids(path):
    """PIDs listed in an existing PID,... file; None when it is not such a file."""
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rdr = csv.DictReader(fh)
            low = {(k or "").strip().lower(): k for k in (rdr.fieldnames or [])}
            if "pid" not in low:
                return None if (rdr.fieldnames or []) else []
            return [(r[low["pid"]] or "").strip() for r in rdr if (r[low["pid"]] or "").strip()]
    except (OSError, UnicodeDecodeError, csv.Error):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", help="base list: PID,SMILES, one row per polymer")
    ap.add_argument("n", type=int)
    ap.add_argument("--out", default="SMILES.csv", help="replica list (default SMILES.csv, the list the pipeline reads)")
    ap.add_argument("--map", default="replicas.csv")
    ap.add_argument("--force", action="store_true", help="overwrite an existing --out that is not a replica list")
    ap.add_argument("--allow-replica-names", action="store_true",
                    help="accept base PIDs of the form <name>R<number>")
    a = ap.parse_args()
    if a.n < 1:
        stop("N must be at least 1")
    src, out, mp = Path(a.smiles), Path(a.out), Path(a.map)
    if not src.is_file():
        stop(f"{src} not found")
    for name, p in (("--out", out), ("--map", mp)):
        if p.resolve() == src.resolve():
            stop(f"{name} {p} is the input file. Keep the base list under another name, for example: "
                 f"mv {src} SMILES_base.csv; make_replicas.py SMILES_base.csv {a.n}")
    if out.resolve() == mp.resolve():
        stop("--out and --map name the same file")
    rows = read_list(src)
    if not rows:
        stop(f"{src} lists no polymer")
    pids = [p for p, _, _ in rows]
    if len(set(pids)) != len(pids):
        dup = sorted({p for p in pids if pids.count(p) > 1})
        stop(f"duplicate PID in {src}: {', '.join(dup[:5])}")
    if not a.allow_replica_names:
        rep = [p for p in pids if REPLICA_NAME.match(p)]
        if rep:
            stop(f"{src} looks like a list that is already expanded: PID {rep[0]}"
                 + (f" and {len(rep) - 1} more have" if len(rep) > 1 else " has")
                 + " the form <name>R<number> that replicas get. Start from the base list (one row per polymer), "
                 "or pass --allow-replica-names if these are base polymers")
    new = {f"{p}R{k}" for p in pids for k in range(1, a.n + 1)}
    if new & set(pids):
        stop("a replica name collides with an existing PID")
    if out.exists() and not a.force:
        have = existing_pids(out)
        if have is None or any(not REPLICA_NAME.match(p) for p in have):
            stop(f"{out} exists and is not a replica list; it would be overwritten. Keep it under another name "
                 f"(for example: mv {out} SMILES_base.csv) or pass --force")
    had = existing_pids(mp) if mp.exists() else None
    with open(out, "w", newline="") as fo, open(mp, "w", newline="") as fm:
        wo, wm = csv.writer(fo), csv.writer(fm)
        wo.writerow(["PID", "SMILES"])
        wm.writerow(["PID", "BASE_PID", "REPLICA", "SEED"])
        for p, s, _ in rows:
            for k in range(1, a.n + 1):
                wo.writerow([f"{p}R{k}", s])
                wm.writerow([f"{p}R{k}", p, k, seed_for(p, k)])
    if had:
        print(f"[NOTE] {mp} existed with {len(had)} replicas and was replaced")
    print(f"[OK] {len(rows)} polymers x {a.n} replicas -> {out}, {mp}")


if __name__ == "__main__":
    main()
