#!/usr/bin/env python3
"""Collect ADEPT2 result files into two tables: one row per run, and one row per ensemble.

Usage: collect_results.py ROOT [ROOT ...] [--replicas replicas.csv] [--out DIR]

Finds every *.result.json under the ROOT folders and writes, in DIR (default: the first ROOT):

  ADEPT2_results.csv    one row per result file:
      pid, base_pid, replica, property, value, err_single, units, converged, err_reliable,
      engine, force_field, charge_method, seed, force_field_requested, seed_applied, file
  ADEPT2_ensemble.csv   one row per (base_pid, property, engine, force_field, charge_method):
      n, mean, std, sem, ci95, err_single_rms, scatter_ratio, chi2_red, chi2_p,
      n_converged, n_err_reliable, units

force_field is the one the builder actually applied when the result file records it (the builder
switches to Dreiding for elements GAFF2 does not cover), else the one requested; a run that fell
back is therefore never averaged with runs that did not. seed_applied is empty when the builder
ran unseeded.

base_pid and replica come from --replicas (the map written by make_replicas.py; columns
PID,BASE_PID,REPLICA,SEED), else from the result file's meta block, else base_pid = pid.

std is the scatter between runs, sem = std/sqrt(n), ci95 the 95% half-width from Student's t.
scatter_ratio = std / rms(single-run error); chi2_p below 0.05 means the runs differ by more than
their single-run errors explain. The ensemble mean uses every run, converged or not; n_converged
says how many passed the convergence check.
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adept_stats as A  # noqa: E402

RUN_COLS = ["pid", "base_pid", "replica", "property", "value", "err_single", "units", "converged", "err_reliable",
            "engine", "force_field", "charge_method", "seed", "force_field_requested", "seed_applied", "file"]
ENS_COLS = ["base_pid", "property", "engine", "force_field", "charge_method", "n", "mean", "std", "sem", "ci95",
            "err_single_rms", "scatter_ratio", "chi2_red", "chi2_p", "n_converged", "n_err_reliable", "units"]


def load_map(path):
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            out[row["PID"].strip()] = (row["BASE_PID"].strip(), row["REPLICA"].strip(), row.get("SEED", "").strip())
    return out


def fmt(v):
    if v is None or v == "":
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return f"{v:.8g}"
    return str(v)


def collect(roots, rep_map):
    rows, seen = [], set()
    for root in roots:
        for path in sorted(Path(root).rglob("*.result.json")):
            if path.resolve() in seen:
                continue
            seen.add(path.resolve())
            try:
                r = A.read_result(path)
            except (ValueError, OSError) as exc:
                print(f"[WARN] skipped {path}: {exc}")
                continue
            meta = r.get("meta") or {}
            pid = r["pid"]
            base, rep, seed = rep_map.get(pid, (meta.get("base_pid") or pid, meta.get("replica", ""), meta.get("seed", "")))
            rows.append({"pid": pid, "base_pid": base, "replica": rep, "property": r["property"], "value": r["value"],
                         "err_single": r.get("err_single"), "units": r.get("units", ""), "converged": r.get("converged") or "",
                         "err_reliable": r.get("err_reliable"), "engine": meta.get("engine", ""),
                         "force_field": meta.get("force_field_used") or meta.get("force_field", ""),
                         "force_field_requested": meta.get("force_field", ""),
                         "seed_applied": meta.get("seed_applied", ""),
                         "charge_method": meta.get("charge_method", ""), "seed": seed, "file": str(path)})
    return rows


def ensembles(rows):
    groups = {}
    for r in rows:
        if r["value"] is None:
            continue
        key = (r["base_pid"], r["property"], r["engine"], r["force_field"], r["charge_method"])
        groups.setdefault(key, []).append(r)
    out = []
    for key in sorted(groups):
        g = groups[key]
        ids = [(r["pid"], r["replica"]) for r in g]
        if len(set(ids)) != len(ids):
            print(f"[WARN] {key}: the same run appears more than once; check the ROOT folders")
        errs = [r["err_single"] for r in g]
        e = A.ensemble_stats([r["value"] for r in g], errs if all(x is not None for x in errs) else None)
        row = dict(zip(ENS_COLS[:5], key))
        row.update({k: e.get(k) for k in ("n", "mean", "std", "sem", "ci95", "err_single_rms", "scatter_ratio", "chi2_red", "chi2_p")})
        row["n_converged"] = sum(r["converged"] == "converged" for r in g)
        row["n_err_reliable"] = sum(bool(r["err_reliable"]) for r in g)
        row["units"] = g[0]["units"]
        if len({r["units"] for r in g}) > 1:
            print(f"[WARN] {key}: runs disagree on units")
        out.append(row)
    return out


def write(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(None if isinstance(r.get(c), float) and r.get(c) != r.get(c) else r.get(c)) for c in cols])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("roots", nargs="+")
    ap.add_argument("--replicas")
    ap.add_argument("--out")
    a = ap.parse_args()
    rows = collect(a.roots, load_map(a.replicas) if a.replicas else {})
    if not rows:
        sys.exit("[ERROR] no *.result.json found")
    out = Path(a.out or a.roots[0])
    out.mkdir(parents=True, exist_ok=True)
    ens = ensembles(rows)
    write(out / "ADEPT2_results.csv", RUN_COLS, rows)
    write(out / "ADEPT2_ensemble.csv", ENS_COLS, ens)
    print(f"[OK] {len(rows)} results -> {out / 'ADEPT2_results.csv'}; {len(ens)} ensembles -> {out / 'ADEPT2_ensemble.csv'}")


if __name__ == "__main__":
    main()
