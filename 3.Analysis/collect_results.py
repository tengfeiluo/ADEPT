#!/usr/bin/env python3
"""Collect ADEPT2 result files into two tables: one row per run, and one row per ensemble.

Usage: collect_results.py ROOT [ROOT ...] [--replicas replicas.csv] [--out DIR]
                          [--allow-duplicates] [--strict]

Finds every *.result.json under the ROOT folders and writes, in DIR (default: the first ROOT):

  ADEPT2_results.csv    one row per run (PID and property):
      pid, base_pid, replica, property, value, err_single, units, converged, err_reliable,
      engine, force_field, charge_method, seed, force_field_requested, seed_applied, file,
      charge_method_applied, valid, err_dof, meta_source, record_ps, seed_check, duplicate
  ADEPT2_ensemble.csv   one row per group of runs that may be averaged: same base_pid, property,
                        engine, force_field, charge_method, charge_method_applied and units, and
                        labeled or not:
      base_pid, property, engine, force_field, charge_method, n, mean, std, sem, ci95,
      err_single_rms, scatter_ratio, chi2_red, chi2_p, n_converged, n_err_reliable, units,
      charge_method_applied, labeled, n_invalid, n_expected, n_missing, n_elsewhere,
      weighted_mean, chi2_red_expected, chi2_p_method, flags
  ADEPT2_skipped.csv    one row per file that was found and not used: file, pid, property, reason
The columns up to "file" and up to "units" are the ones of the first version, with the same
meaning; later columns were added at the end.

What is averaged with what
  force_field is the one the builder actually applied when the result file records it (the
  builder switches to Dreiding for elements GAFF2 does not cover), else the one requested.
  charge_method_applied is the charge scheme the builder really applied (for example "zero" after
  a fallback). Runs that differ in either, in engine, in charge_method or in units are never
  averaged together. Runs without run labels (meta_source "none": the result file was written
  where no run record was found) are kept in a group of their own (labeled = no).

Runs that are left out
  A file that is not a usable result file is skipped with a WARNING and listed in
  ADEPT2_skipped.csv; the other files are still collected.
  A run whose result holds no finite value ("valid": false) is listed in ADEPT2_results.csv with
  valid = no and a blank value, is left out of the mean and counted in n_invalid.
  The same run (PID and property) found in more than one file: copies that agree in every column
  are counted once (WARNING). Copies that disagree stop the collector with an ERROR and exit
  status 1 and no table is written; with --allow-duplicates the newest file (modification time)
  is used and the row says so in the column "duplicate".

Replica map
  base_pid and replica come from --replicas (the map written by make_replicas.py; default:
  replicas.csv in the current folder when it exists), else from the result file's meta block,
  else base_pid = pid. The map is read with the rules of the run side (Files/config.sh): columns
  by the names in the first line (PID, BASE_PID, REPLICA and optionally SEED, in any order and any
  letter case), cells stripped of spaces and of one pair of quotes, PIDs compared as exact text
  ("0012" and "12" are different PIDs). A PID listed twice with different values, or a first
  line without the three names, is an ERROR.
  With a map, n_expected is the number of replicas the map lists for the polymer, n_missing the
  number of those with no result file for the property, n_elsewhere the number whose result is in
  another group. For a group whose runs are all in the map,
  n + n_invalid + n_missing + n_elsewhere = n_expected.

Statistics
  std is the scatter between runs, sem = std/sqrt(n), ci95 the 95% half-width from Student's t.
  mean is the plain mean; weighted_mean is the inverse-variance weighted mean that chi2_red
  refers to. scatter_ratio = std / rms(single-run error); chi2_p below 0.05 means the runs differ
  by more than their single-run errors explain. The single-run errors are estimates from a few
  blocks; their degrees of freedom (err_dof, per run) are passed on so that chi2_p allows for it
  (chi2_p_method says how it was obtained; chi2_red_expected is the value to compare chi2_red
  with). For result files written before err_dof existed it is taken from details.err_dof or from
  the wording of err_method ("standard error of 5 blocks" -> 4).
  The ensemble mean uses every valid run, converged or not; n_converged says how many passed the
  convergence check. n_err_reliable counts the runs whose error bar is marked reliable and whose
  status is not "drifting".

Warnings (each is printed as "[WARN] ..." and named in the column "flags" of the ensemble rows
it concerns): skipped files, duplicates, invalid runs, a ROOT that does not exist or holds no
result file, replicas of the map without a result, results whose PID is not in the map, runs
without run labels, a polymer and property split over several groups, a seed in the run record
that the builder record does not confirm (seed_check), and record lengths (details.record_ps)
that differ by more than 10% inside one group. With --strict any warning gives exit status 2
(the tables are still written). seed_check: "ok", "differs" (the builder applied another seed),
"not_applied" (a seed is recorded but the builder record has none), or empty (no seed).
"""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adept_stats as A  # noqa: E402

RUN_COLS = ["pid", "base_pid", "replica", "property", "value", "err_single", "units", "converged", "err_reliable",
            "engine", "force_field", "charge_method", "seed", "force_field_requested", "seed_applied", "file",
            "charge_method_applied", "valid", "err_dof", "meta_source", "record_ps", "seed_check", "duplicate"]
ENS_COLS = ["base_pid", "property", "engine", "force_field", "charge_method", "n", "mean", "std", "sem", "ci95",
            "err_single_rms", "scatter_ratio", "chi2_red", "chi2_p", "n_converged", "n_err_reliable", "units",
            "charge_method_applied", "labeled", "n_invalid", "n_expected", "n_missing", "n_elsewhere",
            "weighted_mean", "chi2_red_expected", "chi2_p_method", "flags"]
SKIP_COLS = ["file", "pid", "property", "reason"]
KEY_COLS = ("base_pid", "property", "engine", "force_field", "charge_method", "charge_method_applied", "units", "labeled")
LENGTH_TOL = 1.10      # record lengths inside one group may differ by this factor before a WARNING


class Warnings:
    """Every "[WARN]" line goes through here, so --strict can count them."""

    def __init__(self):
        self.lines = []

    def add(self, msg):
        self.lines.append(msg)
        print(f"[WARN] {msg}")


def _cell(s):
    """One cell of the replica map, cleaned the way Files/config.sh does it."""
    s = s.replace("\r", "").replace("﻿", "").strip(" \t")
    if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
        s = s[1:-1]
    return s.strip(" \t")


def load_map(path):
    """The replica map as {PID: (BASE_PID, REPLICA, SEED)}. Raises ValueError with a one-line
    message for a map the run side would refuse as well."""
    try:
        lines = Path(path).read_text(encoding="utf-8-sig").split("\n")
    except (OSError, UnicodeDecodeError) as exc:
        raise ValueError(f"replica map {path} cannot be read ({exc.__class__.__name__})")
    col = {_cell(c).upper(): i for i, c in enumerate(lines[0].split(","))} if lines else {}
    if not all(k in col for k in ("PID", "BASE_PID", "REPLICA")):
        raise ValueError(f"replica map {path}: the first line must name the columns PID, BASE_PID and REPLICA "
                         f"(found: {lines[0].strip() if lines else ''!r})")
    out = {}
    for n, line in enumerate(lines[1:], 2):
        cells = line.split(",")

        def get(name):
            i = col.get(name)
            return _cell(cells[i]) if i is not None and i < len(cells) else ""

        pid = get("PID")
        if pid == "":
            continue
        row = (get("BASE_PID"), get("REPLICA"), get("SEED"))
        if pid in out and out[pid] != row:
            raise ValueError(f"replica map {path}: PID {pid} is listed twice with different values (line {n})")
        out[pid] = row
    return out


def fmt(v):
    if v is None or v == "":
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return f"{v:.8g}"
    return str(v)


def _text(v):
    """A label as text. PIDs and labels are compared as exact strings, never as numbers."""
    return "" if v is None else str(v)


def _err_dof(rec):
    """Degrees of freedom of the single-run error: the file's err_dof; for files written before
    that key existed, details.err_dof or the block count named in err_method. None when unknown."""
    for d in (rec.get("err_dof"), (rec.get("details") or {}).get("err_dof")):
        if isinstance(d, int) and not isinstance(d, bool) and d >= 1:
            return d
    m = re.search(r"(?:standard error of|jackknife over) (\d+) block", rec.get("err_method") or "")
    if m and int(m.group(1)) >= 2:
        return int(m.group(1)) - 1
    return None


def _seed_check(seeds, applied):
    seeds = {s for s in seeds if s}
    if not seeds:
        return ""
    if not applied:
        return "not_applied"
    return "ok" if seeds == {applied} else "differs"


def find_files(roots, warn):
    """Result files under the roots, each file once even when roots overlap."""
    files, seen = [], set()
    for root in roots:
        root = Path(root)
        if not root.exists():
            warn.add(f"ROOT {root} does not exist; nothing was collected from it")
            continue
        found = [root] if root.is_file() else sorted(root.rglob("*.result.json"))
        if not found:
            warn.add(f"ROOT {root} holds no *.result.json file")
        for path in found:
            if path.resolve() not in seen:
                seen.add(path.resolve())
                files.append(path)
    return files


def read_rows(files, rep_map, warn, skipped):
    rows = []
    for path in files:
        try:
            r = A.read_result(path)
        except (ValueError, OSError) as exc:
            why = str(exc)
            why = why[len(str(path)) + 2:] if why.startswith(f"{path}: ") else why
            warn.add(f"skipped {path}: {why}")
            skipped.append({"file": str(path), "pid": "", "property": "", "reason": why})
            continue
        meta = r.get("meta") or {}
        details = r.get("details") or {}
        pid = r["pid"]
        m_base, m_rep, m_seed = _text(meta.get("base_pid")), _text(meta.get("replica")), _text(meta.get("seed"))
        if pid in rep_map:
            base, rep, seed = rep_map[pid]
            seed = seed or m_seed
            if (m_base and m_base != base) or (m_rep and m_rep != rep):
                warn.add(f"{pid} {r['property']}: the replica map says base {base}, replica {rep}; the run record in "
                         f"{path} says base {m_base}, replica {m_rep}. The map is used")
        else:
            base, rep, seed = m_base or pid, m_rep, m_seed
        engine, ff_req, charge = _text(meta.get("engine")), _text(meta.get("force_field")), _text(meta.get("charge_method"))
        ff = _text(meta.get("force_field_used")) or ff_req
        source = _text(meta.get("meta_source"))
        applied = _text(meta.get("seed_applied"))
        ps = details.get("record_ps")
        valid = bool(r["valid"]) and r["value"] is not None
        rows.append({
            "pid": pid, "base_pid": base, "replica": rep, "property": r["property"],
            "value": r["value"] if valid else None, "err_single": r.get("err_single"), "units": _text(r.get("units")),
            "converged": r.get("converged") or "", "err_reliable": r.get("err_reliable"),
            "engine": engine, "force_field": ff, "charge_method": charge, "seed": seed,
            "force_field_requested": ff_req, "seed_applied": applied, "file": str(path),
            "charge_method_applied": _text(meta.get("charge_method_applied")), "valid": valid, "err_dof": _err_dof(r),
            "meta_source": source,
            "record_ps": float(ps) if isinstance(ps, (int, float)) and not isinstance(ps, bool) and math.isfinite(ps) else None,
            "seed_check": _seed_check((seed, m_seed), applied), "duplicate": "",
            # not columns of the table
            "labeled": "no" if source == "none" or not (engine or ff or charge) else "yes",
            "in_map": pid in rep_map, "mtime": path.stat().st_mtime,
        })
    return rows


def resolve_duplicates(rows, allow, warn, skipped):
    """One row per run (PID and property). Returns (rows kept, list of conflict messages)."""
    by_run = {}
    for r in rows:
        by_run.setdefault((r["pid"], r["property"]), []).append(r)
    kept, conflicts, copies = [], [], []
    same_cols = [c for c in RUN_COLS if c not in ("file", "duplicate")]
    for (pid, prop), g in by_run.items():
        if len(g) == 1:
            kept.append(g[0])
            continue
        files = ", ".join(r["file"] for r in g)
        if all([r[c] for c in same_cols] == [g[0][c] for c in same_cols] for r in g[1:]):
            keep = g[0]
            keep["duplicate"] = f"{len(g)} identical copies, counted once"
            reason = f"identical copy of {keep['file']}"
            copies.append(f"{pid} {prop} ({len(g)} files)")
        elif allow:
            keep = max(g, key=lambda r: (r["mtime"], r["file"]))
            keep["duplicate"] = f"newest of {len(g)} files that disagree"
            reason = f"older result of the same run; {keep['file']} is used (--allow-duplicates)"
            warn.add(f"{pid} {prop}: the same run was found in {len(g)} files that disagree; the newest is used "
                     f"({keep['file']}) because of --allow-duplicates ({files})")
        else:
            conflicts.append(f"{pid} {prop}: the same run was found in {len(g)} files that disagree: {files}")
            continue
        kept.append(keep)
        skipped.extend({"file": r["file"], "pid": pid, "property": prop, "reason": reason} for r in g if r is not keep)
    if copies:
        warn.add(f"{len(copies)} run(s) were found in more than one file with the same content; each is counted once "
                 f"and the other copies are listed as skipped: {_some(copies)}")
    order = {id(r): i for i, r in enumerate(rows)}
    kept.sort(key=lambda r: order[id(r)])
    return kept, conflicts


def ensembles(rows, rep_map, warn):
    groups, present = {}, {}
    for r in rows:
        groups.setdefault(tuple(r[c] for c in KEY_COLS), []).append(r)
        present.setdefault((r["base_pid"], r["property"]), set()).add(r["pid"])
    expected = {}
    for pid, (base, _, _) in rep_map.items():
        expected.setdefault(base, set()).add(pid)
    n_groups = {}
    for key in groups:
        n_groups[key[:2]] = n_groups.get(key[:2], 0) + 1

    out = []
    for key in sorted(groups):
        g = groups[key]
        base, prop = key[0], key[1]
        name = f"{base} {prop}"
        # in PID order, so that no number of the row depends on the order in which the files were found
        # (the p value with err_dof comes from a fixed-seed simulation that follows the order of the runs)
        good = sorted((r for r in g if r["valid"]), key=lambda r: (r["pid"], r["file"]))
        flags = []
        errs = [r["err_single"] for r in good]
        dofs = [r["err_dof"] for r in good]
        e = A.ensemble_stats([r["value"] for r in good], errs if all(x is not None for x in errs) else None,
                             err_dof=dofs if any(d is not None for d in dofs) else None)
        row = dict(zip(KEY_COLS, key))
        row.update({k: e.get(k) for k in ("n", "mean", "std", "sem", "ci95", "err_single_rms", "scatter_ratio", "chi2_red",
                                          "chi2_p", "weighted_mean", "chi2_red_expected", "chi2_p_method")})
        row["n_converged"] = sum(r["converged"] == "converged" for r in good)
        # a result that is still drifting has no meaningful error bar, whatever its own flag says
        row["n_err_reliable"] = sum(r["err_reliable"] is True and r["converged"] != "drifting" for r in good)
        row["n_invalid"] = len(g) - len(good)
        if row["n_invalid"]:
            flags.append("invalid")
        if any(r["duplicate"] for r in g):
            flags.append("duplicates")
        if key[-1] == "no":
            flags.append("unlabeled")
        if n_groups[key[:2]] > 1:
            flags.append("split")
        if any(r["seed_check"] in ("differs", "not_applied") for r in g):
            flags.append("seed")
        ps = [r["record_ps"] for r in good if r["record_ps"]]
        if ps and max(ps) > LENGTH_TOL * min(ps):
            flags.append("record_length")
            warn.add(f"{name}: record lengths differ by more than {round(100 * (LENGTH_TOL - 1))}% inside one group "
                     f"({min(ps):g} to {max(ps):g} ps); values from records of different length are averaged together")
        if base in expected:
            here = {r["pid"] for r in g}
            have = present[(base, prop)]
            row["n_expected"] = len(expected[base])
            row["n_missing"] = len(expected[base] - have)
            row["n_elsewhere"] = len((expected[base] & have) - here)
            if row["n_missing"]:
                flags.append("missing")
        if rep_map and any(not r["in_map"] for r in g):
            flags.append("not_in_map")
        row["flags"] = "; ".join(flags)
        out.append(row)

    # warnings that concern a polymer and property as a whole, once each
    for (base, prop), k in sorted(n_groups.items()):
        if k > 1:
            parts = [dict(zip(KEY_COLS, key)) for key in sorted(groups) if key[:2] == (base, prop)]
            differ = [c for c in KEY_COLS[2:] if len({p[c] for p in parts}) > 1]
            desc = "; ".join(", ".join(f"{c} {p[c] or '(blank)'}" for c in differ) + f": {len(groups[tuple(p[c] for c in KEY_COLS)])} run(s)"
                             for p in parts)
            warn.add(f"{base} {prop}: the runs fall into {k} groups that are not averaged together ({desc})")
    for (base, prop), have in sorted(present.items()):
        missing = sorted(expected.get(base, set()) - have)
        if missing:
            warn.add(f"{base} {prop}: {len(missing)} of the {len(expected[base])} replicas in the map have no result file: "
                     + ", ".join(f"{p} (replica {rep_map[p][1]})" for p in missing))
    bases_seen = {b for b, _ in present}
    for base in sorted(set(expected) - bases_seen):
        warn.add(f"{base}: none of the {len(expected[base])} replicas in the map has a result file")
    return out


def write(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(None if isinstance(r.get(c), float) and r.get(c) != r.get(c) else r.get(c)) for c in cols])


def _some(items, limit=8):
    items = list(items)
    return ", ".join(items[:limit]) + (f" and {len(items) - limit} more" if len(items) > limit else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("roots", nargs="+")
    ap.add_argument("--replicas", help="replica map (default: replicas.csv in the current folder when it exists)")
    ap.add_argument("--out")
    ap.add_argument("--allow-duplicates", action="store_true",
                    help="when files of the same run disagree, use the newest instead of stopping")
    ap.add_argument("--strict", action="store_true", help="exit status 2 when any warning was printed")
    a = ap.parse_args()

    warn, skipped = Warnings(), []
    map_path = a.replicas or ("replicas.csv" if Path("replicas.csv").is_file() else None)
    rep_map = {}
    if map_path:
        try:
            rep_map = load_map(map_path)
        except ValueError as exc:
            sys.exit(f"[ERROR] {exc}")
        print(f"[INFO] replica map {map_path}: {len(rep_map)} PIDs" + ("" if rep_map else " (no replicas listed; not used)"))

    rows = read_rows(find_files(a.roots, warn), rep_map, warn, skipped)
    if not rows:
        sys.exit("[ERROR] no usable *.result.json found" if skipped else "[ERROR] no *.result.json found")
    dirs = [Path(r) for r in a.roots if Path(r).is_dir()]
    out = Path(a.out) if a.out else (dirs[0] if dirs else Path(a.roots[0]).parent)
    rows, conflicts = resolve_duplicates(rows, a.allow_duplicates, warn, skipped)
    if conflicts:
        for c in conflicts:
            print(f"[ERROR] {c}")
        stale = [f for f in ("ADEPT2_results.csv", "ADEPT2_ensemble.csv") if (out / f).exists()]
        sys.exit("[ERROR] no table written. Remove the outdated files, or pass --allow-duplicates to use the newest file "
                 "of each run." + (f" The tables already in {out} are from an earlier call and were not updated." if stale else ""))

    for r in rows:
        if not r["valid"]:
            warn.add(f"{r['pid']} {r['property']}: the result holds no finite value (\"valid\": false); it is listed with "
                     f"valid = no and left out of the mean ({r['file']})")
    unlabeled = [r for r in rows if r["labeled"] == "no"]
    if unlabeled:
        warn.add(f"{len(unlabeled)} result file(s) carry no run labels (written where no run record was found): "
                 + _some(f"{r['pid']} {r['property']}" for r in unlabeled)
                 + ". They are kept in a group of their own and are not averaged with labeled runs")
    for check, text in (("differs", "the builder record says another seed was applied than the run record or the replica map give"),
                        ("not_applied", "a seed is recorded but the builder record does not confirm it (unseeded build, or no builder record)")):
        hit = [r for r in rows if r["seed_check"] == check]
        if hit:
            warn.add(f"seed check, {len(hit)} result file(s): {text}: "
                     + _some(f"{r['pid']} {r['property']} (seed {r['seed']}, applied {r['seed_applied'] or 'none'})" for r in hit))
    if rep_map:
        stray = sorted({r["pid"] for r in rows if not r["in_map"]})
        if stray:
            warn.add(f"{len(stray)} PID(s) with results are not in the replica map and are grouped by their own run labels: "
                     + _some(stray))

    ens = ensembles(rows, rep_map, warn)
    out.mkdir(parents=True, exist_ok=True)
    write(out / "ADEPT2_results.csv", RUN_COLS, rows)
    write(out / "ADEPT2_ensemble.csv", ENS_COLS, ens)
    write(out / "ADEPT2_skipped.csv", SKIP_COLS, skipped)
    if skipped:
        print(f"Skipped files ({len(skipped)}), also in {out / 'ADEPT2_skipped.csv'}:")
        for s in skipped:
            print(f"  {s['file']}: {s['reason']}")
    n_bad = sum(not r["valid"] for r in rows)
    print(f"[OK] {len(rows)} results" + (f" ({n_bad} invalid)" if n_bad else "") + f" -> {out / 'ADEPT2_results.csv'}; "
          f"{len(ens)} ensembles -> {out / 'ADEPT2_ensemble.csv'}; {len(skipped)} files skipped; {len(warn.lines)} warnings")
    if a.strict and warn.lines:
        print(f"[STRICT] {len(warn.lines)} warning(s): exit status 2")
        sys.exit(2)


if __name__ == "__main__":
    main()
