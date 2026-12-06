#!/usr/bin/env python3
"""Expand a SMILES list into N independent replicas of every polymer.

Usage: make_replicas.py SMILES.csv N [--out SMILES_replicas.csv] [--map replicas.csv]

Writes --out   PID,SMILES with N rows per input polymer; replica k of <PID> is named <PID>R<k>
       --map   PID,BASE_PID,REPLICA,SEED; read by collect_results.py to group replicas

Run the pipeline on --out as on any SMILES file; each row is built and simulated separately.
SEED is fixed by (BASE_PID, k), so the list can be regenerated. Files/config.sh exports it as
ADEPT_SEED and the structure builder seeds its random numbers with it (1.AmorphousGeneration/
apg_meta.py), so every replica is a different, repeatable build. The LAMMPS thermostat seeds in
2.Simulations are the same for every replica.
"""
import argparse
import csv
import hashlib
import sys


def seed_for(base, k):
    return int(hashlib.sha256(f"{base}:{k}".encode()).hexdigest()[:8], 16) % 2147483647 + 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles")
    ap.add_argument("n", type=int)
    ap.add_argument("--out", default="SMILES_replicas.csv")
    ap.add_argument("--map", default="replicas.csv")
    a = ap.parse_args()
    if a.n < 1:
        sys.exit("[ERROR] N must be at least 1")
    with open(a.smiles, newline="", encoding="utf-8-sig") as fh:
        rdr = csv.DictReader(fh)
        low = {k.lower(): k for k in (rdr.fieldnames or [])}
        if "pid" not in low or "smiles" not in low:
            sys.exit("[ERROR] input needs PID and SMILES columns")
        rows = [(r[low["pid"]].strip(), r[low["smiles"]].strip()) for r in rdr if (r[low["pid"]] or "").strip()]
    pids = [p for p, _ in rows]
    if len(set(pids)) != len(pids):
        sys.exit("[ERROR] duplicate PID in the input")
    new = {f"{p}R{k}" for p in pids for k in range(1, a.n + 1)}
    if new & set(pids):
        sys.exit("[ERROR] a replica name collides with an existing PID")
    with open(a.out, "w", newline="") as fo, open(a.map, "w", newline="") as fm:
        wo, wm = csv.writer(fo), csv.writer(fm)
        wo.writerow(["PID", "SMILES"])
        wm.writerow(["PID", "BASE_PID", "REPLICA", "SEED"])
        for p, s in rows:
            for k in range(1, a.n + 1):
                wo.writerow([f"{p}R{k}", s])
                wm.writerow([f"{p}R{k}", p, k, seed_for(p, k)])
    print(f"[OK] {len(rows)} polymers x {a.n} replicas -> {a.out}, {a.map}")


if __name__ == "__main__":
    main()
