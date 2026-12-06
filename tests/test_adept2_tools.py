#!/usr/bin/env python3
"""End-to-end tests of calc_series.py, calc_Kfluct.py, make_replicas.py and collect_results.py on
files with known answers, and of the chain run record -> calculators -> collector.

Run:  python3 -B -W ignore tests/test_adept2_tools.py     (about half a minute)
Prints one line per check, then ALL PASS or the failed checks; exit status 1 on a failure.
Needs python3, numpy and scipy only (no LAMMPS, pysimm, RDKit or HTCondor): the NPT records are
synthetic, with a known bulk modulus and density.

Random numbers: every generator is offset by the environment variable ADEPT_TEST_SEED (default 0,
the shipped seeds), so the checks can be repeated on other random records:
    for s in $(seq 1 20); do ADEPT_TEST_SEED=$s python3 -B -W ignore tests/test_adept2_tools.py | tail -1; done
Checks on rates use rate_band (4 binomial standard deviations). Checks that must hold for any
record are exact comparisons with an independent calculation. Two records are pinned (fixed seed,
whatever ADEPT_TEST_SEED is); the comment at each says why.
"""
import contextlib
import csv
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import types
from pathlib import Path

import numpy as np
from scipy import stats as st
from scipy.signal import lfilter

ROOT = Path(__file__).resolve().parent.parent
AN = ROOT / "3.Analysis"
sys.path.insert(0, str(AN))
import adept_stats as A  # noqa: E402
import calc_Kfluct as KF  # noqa: E402
import collect_results as CR  # noqa: E402
import make_replicas as MR  # noqa: E402

SEED = int(os.environ.get("ADEPT_TEST_SEED", "0"))
FAILS = []
# the calculators must not pick up settings of the shell the tests are started from
ENV = {k: v for k, v in os.environ.items() if not k.startswith("ADEPT_") and k != "CHARGE_METHOD"}


def rng_for(tag):
    """Independent generator per test group; all of them move with ADEPT_TEST_SEED."""
    return np.random.default_rng([20261206, tag, SEED])


def check(name, cond, info=""):
    cond = bool(cond)
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {' | '.join(str(info).split(chr(10)))[:300]}")


def near(cell, want, rel=1e-7):
    """A number read from a table (written with 8 significant digits) against the expected value."""
    return abs(float(cell) - want) <= rel * max(abs(want), 1e-300)


def rate_band(p, n, z=4.0):
    """Accepted range for a rate measured on n independent cases when the true rate is p:
    p +- z binomial standard deviations (a correct code falls outside 1 time in 16,000)."""
    half = z * math.sqrt(p * (1.0 - p) / n)
    return max(0.0, p - half), min(1.0, p + half)


def run(*args, cwd=None, env=None, ok=True):
    r = subprocess.run([sys.executable, "-B", "-W", "ignore", *map(str, args)], cwd=cwd, env=ENV if env is None else env,
                       capture_output=True, text=True)
    if ok and r.returncode != 0:
        print(r.stdout, r.stderr)
    return r


def collect(*args):
    """collect_results.py called in this process (same code path as the command line, without
    the start-up time). Returns (exit status, everything printed)."""
    buf, old = io.StringIO(), sys.argv
    sys.argv = ["collect_results.py", *map(str, args)]
    rc = 0
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            try:
                CR.main()
            except SystemExit as exc:
                if isinstance(exc.code, str):
                    print(exc.code)
                    rc = 1
                else:
                    rc = int(exc.code or 0)
    finally:
        sys.argv = old
    return rc, buf.getvalue()


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def clean(text):
    return "Traceback" not in text


# ------------------------------------------------------------------ synthetic NPT records
KB, A3 = 1.380649e-23, 1.0e-30
T0, V0, K0 = 300.0, 64000.0, 3.0                       # K, A^3, GPa (the true bulk modulus)
VAR0 = KB * T0 * V0 * A3 / (K0 * 1e9) / A3 ** 2       # variance of V that gives K0, A^6
SD0 = math.sqrt(VAR0)


def ar1(rng, n, tau, sd):
    phi = math.exp(-1.0 / tau)
    e = rng.standard_normal(n) * math.sqrt(1 - phi * phi)
    e[0] = rng.standard_normal()
    return sd * lfilter([1.0], [1.0, -phi], e)


def tv(rng, n, tau_fast=10.0, slow_frac=0.0, tau_slow=1000.0, k_rise=0.0):
    """(T, V) with K = K0. slow_frac of var(V) sits in a mode of tau_slow rows. k_rise: K rises by
    this fraction of K0 from the start of the record to its end."""
    f = ar1(rng, n, tau_fast, SD0 * math.sqrt(1 - slow_frac))
    if slow_frac:
        f = f + ar1(rng, n, tau_slow, SD0 * math.sqrt(slow_frac))
    if k_rise:
        f = f / np.sqrt(1.0 + k_rise * (np.arange(n) / (n - 1) - 0.5))
    return np.column_stack([T0 + ar1(rng, n, 5.0, 3.0), V0 + f])


def write_npt(path, d, rho0=1.0):
    """The record in the fix-print layout of lammps_emd.in: T E P V rho, one '#' header line."""
    rho = rho0 * V0 / d[:, 1]
    np.savetxt(path, np.column_stack([d[:, 0], np.zeros(len(d)), np.zeros(len(d)), d[:, 1], rho]),
               fmt="%.6f %.1f %.1f %.5f %.9f", header="T E P V rho")


def k_direct(t, v):
    """K = kB <T> <V> / var(V) in GPa, written out here independently of calc_Kfluct.py."""
    return 1.380649e-23 * np.mean(t) * np.mean(v) / np.var(v) / 1.0e-30 / 1.0e9


# ---------------------------------------------------------------------------- make_replicas
def test_replicas(tmp):
    (tmp / "S.csv").write_text("PID,SMILES\nP1,*CC*\nP2,*CC(*)C\n")
    r = run(AN / "make_replicas.py", tmp / "S.csv", 3, "--out", tmp / "Sr.csv", "--map", tmp / "map.csv")
    rows, mp = table(tmp / "Sr.csv"), table(tmp / "map.csv")
    check("replicas: 2 polymers x 3 -> 6 rows", r.returncode == 0 and len(rows) == 6 and len(mp) == 6)
    check("replicas: names and SMILES", [x["PID"] for x in rows] == ["P1R1", "P1R2", "P1R3", "P2R1", "P2R2", "P2R3"]
          and rows[3]["SMILES"] == "*CC(*)C")
    check("replicas: map base and number", (mp[4]["BASE_PID"], mp[4]["REPLICA"]) == ("P2", "2"))
    seeds = [int(x["SEED"]) for x in mp]
    check("replicas: seeds distinct, in 1..2^31-1", len(set(seeds)) == 6 and all(1 <= s <= 2147483647 for s in seeds))
    check("replicas: seeds are the published function of (base PID, replica number)",
          seeds[:2] == [254381842, 547221543] and seeds[3] == 385686280, str(seeds[:4]))
    check("replicas: map columns are PID,BASE_PID,REPLICA,SEED", (tmp / "map.csv").read_text().splitlines()[0] == "PID,BASE_PID,REPLICA,SEED")
    run(AN / "make_replicas.py", tmp / "S.csv", 3, "--out", tmp / "Sr2.csv", "--map", tmp / "map2.csv")
    check("replicas: regenerating gives the same seeds", (tmp / "map.csv").read_text() == (tmp / "map2.csv").read_text())
    (tmp / "dup.csv").write_text("PID,SMILES\nP1,*CC*\nP1,*CC*\n")
    check("replicas: duplicate PID rejected", run(AN / "make_replicas.py", tmp / "dup.csv", 2, "--out", tmp / "x.csv",
                                                  "--map", tmp / "y.csv", ok=False).returncode != 0)

    # rows that cannot be used give one [ERROR] line, not a traceback, and write nothing
    def refused(tag, text, *extra, name="S.csv", pre=None):
        d = tmp / f"rep_{tag}"
        d.mkdir()
        (d / name).write_text(text)
        if pre:
            pre(d)
        before = {p.name: p.read_text() for p in d.iterdir()}
        r = run(AN / "make_replicas.py", name, 2, *extra, cwd=d, ok=False)
        after = {p.name: p.read_text() for p in d.iterdir()}
        return r, before == after, d

    r, same, _ = refused("short", "PID,SMILES\nP1,*CC*\nP2\n")
    check("replicas: a row without a SMILES field is an [ERROR] naming the PID, no traceback, nothing written",
          r.returncode == 1 and "[ERROR]" in r.stderr and "P2 has no SMILES" in r.stderr and clean(r.stderr) and same, r.stderr.strip()[:120])
    r, same, _ = refused("empty", "PID,SMILES\nP1,\n")
    check("replicas: an empty SMILES field is refused", r.returncode == 1 and "P1 has no SMILES" in r.stderr and same)
    r, same, d = refused("expanded", "PID,SMILES\nP1R1,*CC*\nP1R2,*CC*\n")
    check("replicas: an already expanded list is refused with a message", r.returncode == 1 and "already expanded" in r.stderr and same,
          r.stderr.strip()[:100])
    r = run(AN / "make_replicas.py", "S.csv", 2, "--allow-replica-names", "--out", "o.csv", cwd=d)
    check("replicas: --allow-replica-names accepts base PIDs of that form",
          r.returncode == 0 and [x["PID"] for x in table(d / "o.csv")] == ["P1R1R1", "P1R1R2", "P1R2R1", "P1R2R2"])
    r, same, _ = refused("outin", "PID,SMILES\nP1,*CC*\n", "--out", "S.csv")
    check("replicas: --out equal to the input is refused and the input is untouched", r.returncode == 1 and "is the input file" in r.stderr and same)
    r, same, _ = refused("mapin", "PID,SMILES\nP1,*CC*\n", "--map", "S.csv")
    check("replicas: --map equal to the input is refused", r.returncode == 1 and same)
    r, same, _ = refused("base", "PID,SMILES\nP1,*CC*\n", name="SMILES_base.csv",
                         pre=lambda d: (d / "SMILES.csv").write_text("PID,SMILES\nP5,*CC*\nP6,*CC*\n"))
    check("replicas: an existing SMILES.csv that is not a replica list is not overwritten",
          r.returncode == 1 and "not a replica list" in r.stderr and same, r.stderr.strip()[:100])
    # the documented use: base list under another name, default output names, header-only map present
    d = tmp / "rep_default"
    d.mkdir()
    (d / "SMILES_base.csv").write_text("PID,SMILES\nP1,*CC*\n")
    shutil.copy(ROOT / "replicas.csv", d / "replicas.csv")       # the repository ships a map with only the header line
    r = run(AN / "make_replicas.py", "SMILES_base.csv", 2, cwd=d)
    first = {n: (d / n).read_text() for n in ("SMILES.csv", "replicas.csv")} if r.returncode == 0 else {}
    check("replicas: default output is SMILES.csv (the list the pipeline reads) and replicas.csv",
          r.returncode == 0 and first.get("SMILES.csv", "").split() == ["PID,SMILES", "P1R1,*CC*", "P1R2,*CC*"]
          and first.get("replicas.csv", "").split()[1] == "P1R1,P1,1,254381842")
    r = run(AN / "make_replicas.py", "SMILES_base.csv", 2, cwd=d)
    check("replicas: running again writes the same two files",
          r.returncode == 0 and first == {n: (d / n).read_text() for n in ("SMILES.csv", "replicas.csv")})
    r = run(AN / "make_replicas.py", "SMILES.csv", 2, cwd=d, ok=False)
    check("replicas: expanding the replica list itself is refused, files unchanged",
          r.returncode == 1 and first == {n: (d / n).read_text() for n in ("SMILES.csv", "replicas.csv")})
    r = run(AN / "make_replicas.py", "SMILES_base.csv", 2, "--force", cwd=tmp / "rep_base")
    check("replicas: --force overwrites an existing SMILES.csv that is not a replica list",
          r.returncode == 0 and [x["PID"] for x in table(tmp / "rep_base" / "SMILES.csv")] == ["P1R1", "P1R2"])
    r, same, _ = refused("collide", "PID,SMILES\nP1,*CC*\nP1R1,*CC*\n", "--allow-replica-names", "--out", "o.csv")
    check("replicas: a replica name that equals a PID of the list is refused", r.returncode == 1 and "collides" in r.stderr and same)
    r = run(AN / "make_replicas.py", tmp / "S.csv", 0, "--out", tmp / "n0.csv", "--map", tmp / "n0map.csv", ok=False)
    check("replicas: N = 0 is refused, nothing written", r.returncode == 1 and "at least 1" in r.stderr and not (tmp / "n0.csv").exists())
    doc = (AN / "make_replicas.py").read_text()
    check("replicas: the text no longer promises a repeatable build", "repeatable build" not in doc and "not a promise of the same structure" in doc)
    return mp


# ------------------------------------------------------------------------------ calc_series
def test_series(tmp, mp):
    rng = rng_for(1)
    # density-like column 5: run k has true mean mu_k; noise AR(1) phi 0.9 with sd 0.004
    phi, sd, n = 0.9, 0.004, 40000
    true = {"P1": 1.000, "P2": 1.200}
    offs = {"P1": [0.000, 0.000, 0.000], "P2": [-0.010, 0.000, 0.010]}   # P2: real sample-to-sample scatter
    sem_true = sd * math.sqrt((1 + phi) / (1 - phi) / (0.9 * n))
    vals, cols = {}, {}
    for base in ("P1", "P2"):
        for k in (1, 2, 3):
            pid = f"{base}R{k}"
            e = rng.standard_normal(n) * sd * math.sqrt(1 - phi * phi)
            x = np.empty(n)
            x[0] = rng.standard_normal() * sd
            for i in range(1, n):
                x[i] = phi * x[i - 1] + e[i]
            col5 = true[base] + offs[base][k - 1] + x
            d = tmp / "runs" / pid
            d.mkdir(parents=True)
            np.savetxt(d / "rec.dat", np.column_stack([np.full(n, 300.0), np.zeros(n), np.zeros(n), np.full(n, 4e4), col5]),
                       header="T E P V rho")
            meta = d / "meta.json"
            meta.write_text(json.dumps({"engine": "lammps", "force_field": "gaff2", "charge_method": "RESP"}))
            r = run(AN / "calc_series.py", pid, "DENSITY", "--file", "rec.dat", "--col", 5, "--units", "g/cm3", cwd=d,
                    env=dict(ENV, ADEPT_RUN_META=str(meta)))
            res = A.read_result(d / f"{pid}_DENSITY.result.json")
            vals[pid], cols[pid] = res, col5
            direct = col5[int(0.1 * n):].mean()
            check(f"series {pid}: value equals the direct mean", abs(res["value"] - direct) < 1e-12 and r.stdout.startswith("[OK]"))
    errs = np.array([v["err_single"] for v in vals.values()])
    # 9 degrees of freedom: err / exact = sqrt(chi2_9 / 9); 0.25 and 2.1 are its 5e-5 and 1 - 9e-6 quantiles,
    # the mean of six has sd 0.1 around 0.97
    check("series: error bars scatter around the exact standard error (9 dof: each within 0.25-2.1, mean within 0.58-1.37)",
          np.all((errs / sem_true > 0.25) & (errs / sem_true < 2.1)) and 0.58 < (errs / sem_true).mean() < 1.37,
          f"ratios {np.round(errs / sem_true, 2)}")
    z = [(vals[f'{b}R{k}']['value'] - true[b] - offs[b][k - 1]) / vals[f'{b}R{k}']['err_single'] for b in true for k in (1, 2, 3)]
    check("series: all six values within 7 error bars of the truth", max(abs(v) for v in z) < 7, f"z {np.round(z, 2)}")
    check("series: stationary records marked converged", all(v["converged"] == "converged" for v in vals.values()),
          str([v["converged"] for v in vals.values()]))
    check("series: meta copied from ADEPT_RUN_META", vals["P1R1"]["meta"]["charge_method"] == "RESP")
    # tau from the autocorrelation sum: relative sd about 7% on this record, so 4 sd around 0.95 ps
    check("series: details hold the autocorrelation time", vals["P1R1"]["details"]["n_eff_acf"] > 1000 and 0.65 < vals["P1R1"]["details"]["tau_acf_ps"] < 1.3,
          f"tau {vals['P1R1']['details']['tau_acf_ps']:.2f} ps (exact 0.95)")
    d1 = tmp / "runs" / "P1R1"
    check("series: column out of range rejected", run(AN / "calc_series.py", "P1R1", "X", "--file", "rec.dat", "--col", 9,
                                                     "--units", "u", cwd=d1, ok=False).returncode != 0)

    # what the file says must be what adept_stats gives for the kept rows (exact), with its degrees of freedom
    x = np.loadtxt(d1 / "rec.dat")[int(0.1 * n):, 4]
    s = A.series_stats(x, dt=0.1)
    r1 = vals["P1R1"]
    check("series: err_single is the 10-block error of adept_stats for the kept rows", r1["err_single"] == s["err"] and r1["err_method"] == s["err_method"])
    check("series: err_dof 9 at the top level of the result file", r1["err_dof"] == 9 and r1["valid"] is True)
    check("series: flag and status are those of adept_stats", r1["err_reliable"] == s["err_reliable"]
          and r1["converged"] == A.series_convergence(x, tol=0.01)["status"])
    det = r1["details"]
    check("series: the file says which rows of which record were averaged",
          det["first_row"] == 4001 and det["last_row"] == n and det["rows_in_file"] == n and det["dropped_samples"] == 4000
          and det["record_ps"] == 3600.0 and det["source"] == "rec.dat" and "rows 4001 to 40000" in r1["method"] and "rec.dat" in r1["method"])
    check("series: the DENSITY file says it is not the eq2 density of the older tables", "eq2" in det.get("note", "") and "calc_density.py" in det.get("note", ""))

    # options
    run(AN / "calc_series.py", "P1R1", "RHOSI", "--file", "rec.dat", "--col", 5, "--units", "kg/m3", "--scale", 1000, "--skip", 0.5,
        "--tol", 1e-7, "--dt-ps", 0.2, cwd=d1)
    o = A.read_result(d1 / "P1R1_RHOSI.result.json")
    half = np.loadtxt(d1 / "rec.dat")[n // 2:, 4]
    check("series: --scale and --skip: value is 1000 x the mean of the second half", abs(o["value"] - 1000 * half.mean()) < 1e-9 and o["units"] == "kg/m3"
          and o["details"]["dropped_samples"] == n // 2)
    check("series: --tol reaches the convergence check", o["convergence"]["tol_rel"] == 1e-7 and o["converged"] != "converged")
    check("series: --dt-ps sets the time scale", abs(o["details"]["record_ps"] - 0.2 * (n // 2)) < 1e-6 and o["property"] == "RHOSI")
    check("series: a property without a note gets none", "note" not in o["details"])
    check("series: --dt-ps reaches the autocorrelation time (twice the value at the default 0.1 ps)",
          near(o["details"]["tau_acf_ps"], A.series_stats(1000 * half, dt=0.2)["tau_acf"])
          and near(o["details"]["tau_acf_ps"], 2 * A.series_stats(1000 * half, dt=0.1)["tau_acf"]))
    # a column that is still rising: value written, status drifting, error bar not marked reliable
    ramp = np.loadtxt(d1 / "rec.dat")
    ramp[:, 4] += np.linspace(0.0, 0.05, n)
    np.savetxt(d1 / "ramp.dat", ramp, header="T E P V rho")
    r = run(AN / "calc_series.py", "P1R1", "RAMP", "--file", "ramp.dat", "--col", 5, "--units", "g/cm3", cwd=d1)
    o = A.read_result(d1 / "P1R1_RAMP.result.json")
    sr = A.series_stats(ramp[int(0.1 * n):, 4], dt=0.1)
    check("series: a rising column: exit status 0, status drifting, error bar not marked reliable (as adept_stats says), note in the [OK] line",
          r.returncode == 0 and o["valid"] is True and o["converged"] == "drifting" and o["err_reliable"] is False
          and sr["err_reliable"] is False and "error bar unreliable" in r.stdout, r.stdout.strip()[:150])
    for bad, word in (("-0.1", "--skip"), ("1.0", "--skip"), ("nan", "--skip"), ("0.999", "at least 200")):
        (d1 / "P1R1_SK.result.json").write_text("{}")
        r = run(AN / "calc_series.py", "P1R1", "SK", "--file", "rec.dat", "--col", 5, "--units", "g/cm3", f"--skip={bad}", cwd=d1, ok=False)
        check(f"series: --skip {bad} is refused with a message, no result file",
              r.returncode == 1 and "[ERROR]" in r.stderr and word in r.stderr and clean(r.stderr) and not (d1 / "P1R1_SK.result.json").exists(),
              r.stderr.strip()[:90])

    # a value that is not a number: [FAIL], non-zero exit status, file with valid false
    lines = (d1 / "rec.dat").read_text().splitlines()

    def with_cell(row, text, name):
        new = list(lines)
        p = new[row].split()                 # row counts the header line as 0
        p[4] = text
        new[row] = " ".join(p)
        (d1 / name).write_text("\n".join(new) + "\n")

    for text in ("nan", "inf"):
        with_cell(30001, text, "bad.dat")
        r = run(AN / "calc_series.py", "PN", "DENSITY", "--file", "bad.dat", "--col", 5, "--units", "g/cm3", cwd=d1, ok=False)
        f = d1 / "PN_DENSITY.result.json"
        j = A.read_result(f) if f.exists() else {}
        check(f"series: '{text}' in the kept rows: [FAIL] line, exit status 1, never [OK]",
              r.returncode == 1 and r.stdout.startswith("[FAIL]") and "[OK]" not in r.stdout and "data row 30001" in r.stdout, r.stdout.strip()[:80])
        check(f"series: '{text}' in the kept rows: result file with value null and valid false",
              j.get("valid") is False and j.get("value") is None and j.get("err_reliable") is False and j.get("converged") == "undetermined"
              and "NaN" not in f.read_text() and j["details"]["n_not_finite"] == 1)
    with_cell(100, "nan", "bad.dat")
    r = run(AN / "calc_series.py", "PN", "DENSITY", "--file", "bad.dat", "--col", 5, "--units", "g/cm3", cwd=d1)
    j = A.read_result(d1 / "PN_DENSITY.result.json")
    check("series: 'nan' inside the dropped start has no effect", r.returncode == 0 and j["valid"] and j["value"] == r1["value"])
    # a record that cannot be read: clean message, and the result file of the earlier run is gone
    (d1 / "cut.dat").write_text("\n".join(lines[:300]) + "\n1 2 3 4\n")
    r = run(AN / "calc_series.py", "PN", "DENSITY", "--file", "cut.dat", "--col", 5, "--units", "g/cm3", cwd=d1, ok=False)
    check("series: a broken record gives an [ERROR] line, no traceback", r.returncode == 1 and r.stderr.startswith("[ERROR]") and clean(r.stderr))
    check("series: a failed run leaves no result file of an earlier run behind", not (d1 / "PN_DENSITY.result.json").exists())
    r = run(AN / "calc_series.py", "PN", "DENSITY", "--file", "none.dat", "--col", 5, "--units", "g/cm3", cwd=d1, ok=False)
    check("series: a missing record gives an [ERROR] line", r.returncode == 1 and "not found" in r.stderr and clean(r.stderr))

    # run labels: the record of another PID in the environment is not used; without any record a warning
    other = tmp / "other_meta.json"
    other.write_text(json.dumps({"pid": "ZZ", "engine": "lammps", "force_field": "gaff2", "charge_method": "ESP"}))
    r = run(AN / "calc_series.py", "P1R1", "LBL", "--file", "rec.dat", "--col", 5, "--units", "g/cm3", cwd=d1,
            env=dict(ENV, ADEPT_RUN_META=str(other)))
    j = A.read_result(d1 / "P1R1_LBL.result.json")
    check("series: the run record of another PID is not copied in; the file says it has no labels and a WARNING is printed",
          r.returncode == 0 and j["meta"]["charge_method"] == "" and j["meta"]["meta_source"] == "none" and "WARNING" in r.stderr)
    return vals, true, offs


# ------------------------------------------------------------------------------ calc_Kfluct
def kfluct_args(blocks=5, short_blocks=20, row_ps=0.1, skip=0.1):
    return types.SimpleNamespace(blocks=blocks, short_blocks=short_blocks, row_ps=row_ps, skip=skip)


def kfluct_fields(d, a=None):
    """What calc_Kfluct.py puts into the result file for the kept rows d (same calls as its main)."""
    a = a or kfluct_args()
    k_long, e_long = KF.k_blocks(d, a.blocks)
    k_short, e_short = KF.k_blocks(d, a.short_blocks)
    w = len(d) * a.row_ps / 1000.0
    return KF.adept2_fields(d, a, "rec.dat", k_long, e_long, k_short, e_short, w / a.blocks, w / a.short_blocks, None, 0.0, 0.0)


def test_kfluct_cli(tmp):
    rng = rng_for(2)
    n = 40000
    d = tmp / "kf"
    d.mkdir()
    write_npt(d / "rec.dat", tv(rng, n))
    r = run(AN / "calc_Kfluct.py", "PK", "--file", "rec.dat", cwd=d)
    f = d / "PK_KFLUCT.result.json"
    check("kfluct: the command line writes the KFLUCT result file", r.returncode == 0 and f.exists(), r.stdout[-200:] + r.stderr[-200:])
    if not f.exists():
        return
    j = A.read_result(f)
    old = json.loads((d / "PK_kfluct.json").read_text())
    kept = np.loadtxt(d / "rec.dat")[int(0.1 * n):]
    t, v = kept[:, 0], kept[:, 3]
    kb5 = np.array([k_direct(a, b) for a, b in zip(np.array_split(t, 5), np.array_split(v, 5))])
    kb20 = np.array([k_direct(a, b) for a, b in zip(np.array_split(t, 20), np.array_split(v, 20))])
    check("kfluct: value is the mean of K in 5 windows (independent calculation)", abs(j["value"] - kb5.mean()) < 1e-9 * kb5.mean(),
          f"{j['value']:.6f} vs {kb5.mean():.6f}")
    check("kfluct: err_single is the standard error of the 5 window values, err_dof 4",
          abs(j["err_single"] - kb5.std(ddof=1) / math.sqrt(5)) < 1e-9 and j["err_dof"] == 4 and j["err_method"] == "standard error of 5 blocks")
    check("kfluct: value and error are the numbers of the older files",
          j["value"] == old["K_fluct_GPa"] and j["err_single"] == old["block_sem_GPa"]
          and (d / "PK_KFLUCT_result.dat").read_text() == f"{j['value']:.6g}\n")
    # 36,000 kept rows: K_long scatters by about 2.5% around the true K, the bound is 5 times that
    check("kfluct: value within 12% of the true K of the record", abs(j["value"] / K0 - 1) < 0.12, f"K/K0 {j['value'] / K0:.4f}")
    det, conv = j["details"], j["convergence"]
    fs = A.function_stats(np.column_stack([t, v]), lambda x: k_direct(x[:, 0], x[:, 1]))
    check("kfluct: details hold the whole-record K with its jackknife error (9 dof)",
          abs(det["K_whole_GPa"] - k_direct(t, v)) < 1e-9 and det["K_whole_GPa"] == old["whole_record_GPa"]
          and abs(det["K_whole_err_GPa"] - fs["err"]) < 1e-12 and det["K_whole_err_dof"] == 9)
    check("kfluct: details hold the record, the rows and the window lengths",
          det["n_samples"] == 36000 and det["record_ps"] == 3600.0 and det["skip"] == 0.1 and det["source"] == "rec.dat"
          and abs(det["window_ns"] - 0.72) < 1e-12 and abs(det["short_window_ns"] - 0.18) < 1e-12 and det["blocks"] == 5
          and abs(det["window_dependence_sigma"] - (j["value"] - det["K_whole_GPa"]) / j["err_single"]) < 1e-9)
    check("kfluct: the method text names the windows, the record and the older file",
          "5 consecutive windows of 0.72 ns" in j["method"] and "rec.dat" in j["method"] and "36000 rows" in j["method"] and "KFLUCT_result.dat" in j["method"])
    curve = np.array(conv["curve"])
    check("kfluct: convergence curve at a fixed window: 10 points, f = 0.1 ... 1.0", curve.shape == (10, 2)
          and np.allclose(curve[:, 0], np.arange(1, 11) / 10) and abs(conv["curve_window_ns"] - 0.18) < 1e-12)
    check("kfluct: curve point f is the mean of the short-window K values inside the first f (independent calculation)",
          np.allclose(curve[:, 1], [kb20[:2 * i].mean() for i in range(1, 11)], rtol=1e-9), f"first {curve[0, 1]:.4f}, last {curve[-1, 1]:.4f}")
    check("kfluct: the last curve point is the short-window K", abs(curve[-1, 1] - det["K_short_GPa"]) < 1e-9 and abs(det["K_short_GPa"] - kb20.mean()) < 1e-9)
    fine = [k_direct(a, b) for a, b in zip(np.array_split(t, 80), np.array_split(v, 80))]
    want = A.trend_test(kb20, value=kb20.mean(), tol=0.05, fine_values=fine)
    check("kfluct: status from the trend of the 20 short-window values, tolerance 5%, correlation from 80 finer windows",
          conv["status"] == want["status"] and abs(conv["drift"] - want["drift"]) < 1e-9 and conv["tol_rel"] == 0.05
          and conv["block_corr_values"] == 80 and abs(conv["drift_err"] - want["drift_err"]) < 1e-9, f"{conv['status']}, drift {conv['drift_rel']:+.3f}")
    rel = A.function_reliability(np.column_stack([t, v]), lambda x: k_direct(x[:, 0], x[:, 1]))
    check("kfluct: flag = criteria of adept_stats and not drifting",
          j["err_reliable"] == (rel["err_reliable"] and conv["status"] != "drifting") and abs(det["block_r1"] - rel["block_r1"]) < 1e-9
          and abs(det["n_eff_min"] - rel["n_eff_min"]) < 1e-6)
    check("kfluct: the last line of the output names the result file, the error and the flag",
          "PK_KFLUCT.result.json" in r.stdout.splitlines()[-1] and "4 degrees of freedom" in r.stdout.splitlines()[-1])

    # other block counts
    r = run(AN / "calc_Kfluct.py", "PB", "--file", "rec.dat", "--blocks", 8, "--short-blocks", 3, cwd=d)
    jb = A.read_result(d / "PB_KFLUCT.result.json")
    kb8 = np.array([k_direct(a, b) for a, b in zip(np.array_split(t, 8), np.array_split(v, 8))])
    check("kfluct: --blocks 8: err_dof 7, error of 8 windows", jb["err_dof"] == 7 and abs(jb["err_single"] - kb8.std(ddof=1) / math.sqrt(8)) < 1e-9
          and jb["err_method"] == "standard error of 8 blocks")
    check("kfluct: fewer than 4 short windows: status undetermined with a reason, result file still written",
          r.returncode == 0 and jb["converged"] == "undetermined" and "at least 4" in jb["convergence"]["reason"])
    # arguments and failures
    (d / "PS_KFLUCT.result.json").write_text("{}")
    r = run(AN / "calc_Kfluct.py", "PS", "--file", "rec.dat", "--skip=-0.1", cwd=d, ok=False)
    check("kfluct: a negative --skip is refused with a message; nothing written, old result file removed",
          r.returncode == 1 and "--skip" in r.stderr and clean(r.stderr) and not list(d.glob("PS_*")), r.stderr.strip()[:80])
    lines = (d / "rec.dat").read_text().splitlines()
    (d / "short.dat").write_text("\n".join(lines[:1501]) + "\n")
    run(AN / "calc_Kfluct.py", "PT", "--file", "rec.dat", cwd=d)
    r = run(AN / "calc_Kfluct.py", "PT", "--file", "short.dat", cwd=d, ok=False)
    check("kfluct: a failed run leaves no result file of an earlier run behind", r.returncode != 0 and not (d / "PT_KFLUCT.result.json").exists())
    p = lines[20001].split()
    p[3] = "nan"
    (d / "nan.dat").write_text("\n".join(lines[:20001] + [" ".join(p)] + lines[20002:]) + "\n")
    r = run(AN / "calc_Kfluct.py", "PV", "--file", "nan.dat", cwd=d, ok=False)
    fv = d / "PV_KFLUCT.result.json"
    jv = A.read_result(fv) if fv.exists() else {}
    check("kfluct: 'nan' in the volume column: [kfluct] FAIL, exit status 1, result file with valid false",
          r.returncode == 1 and "[kfluct] FAIL" in r.stdout and jv.get("valid") is False and jv.get("value") is None and jv.get("err_reliable") is False,
          r.stdout.strip().splitlines()[-1][:90])

    # A record that the code before the fix called "drifting" and "error bar reliable" at once
    # (result-io-cli/F1): K rises by 20% over the record, the trend of the 20 short-window values
    # is significant (p 0.03) and the criteria of the reliability flag all pass (its own trend test
    # has p 0.09). Pinned, not moved by ADEPT_TEST_SEED: about 1 record in 12 is of this kind, and
    # seed 149 is one of those with the widest margins among seeds 1 to 300. Should a numpy version
    # draw other numbers for this seed, the next seed whose record is of this kind is used.
    seed, dd, keptd, reld, status = PINNED_DRIFT_SEED, None, None, None, ""
    for seed in range(PINNED_DRIFT_SEED, PINNED_DRIFT_SEED + 200):
        dd = tv(np.random.default_rng(seed), n, k_rise=0.2)
        write_npt(d / "drift.dat", dd)
        keptd = np.loadtxt(d / "drift.dat")[int(0.1 * n):][:, [0, 3]]
        reld = A.function_reliability(keptd, lambda x: k_direct(x[:, 0], x[:, 1]))
        status = kfluct_fields(keptd)["convergence"]["status"]
        if status == "drifting" and reld["err_reliable"] is True:
            break
    run(AN / "calc_Kfluct.py", "PD", "--file", "drift.dat", cwd=d)
    jd = A.read_result(d / "PD_KFLUCT.result.json")
    check("kfluct, pinned record with K rising 20%: called drifting, and the block criteria alone would pass",
          jd["converged"] == "drifting" and status == "drifting" and reld["err_reliable"] is True,
          f"seed {seed}: drift {jd['convergence']['drift_rel']:+.3f}, p {jd['convergence']['p_value']:.3f}, trend_p {reld['trend_p']:.2f}, block_r1 {reld['block_r1']:+.2f}")
    check("kfluct, pinned record: a drifting result is not marked 'error bar reliable'", jd["err_reliable"] is False)
    check("kfluct: reliable_flag: drifting is never reliable; undetermined and converged follow the criteria; a NaN error is not reliable",
          KF.reliable_flag(True, "drifting", 0.1) is False and KF.reliable_flag(True, "undetermined", 0.1) is True
          and KF.reliable_flag(True, "converged", 0.1) is True and KF.reliable_flag(False, "converged", 0.1) is False
          and KF.reliable_flag(True, "converged", float("nan")) is False)


PINNED_DRIFT_SEED = 149


def test_kfluct_statistics():
    """The numbers behind the KFLUCT error bar and curve, on records with a known K (true K 3 GPa,
    36,000 kept rows of 0.1 ps). Measured values for the verification record are printed."""
    rng = rng_for(3)
    n, reps = 36000, 400
    t68, t95 = float(st.t.ppf(0.5 + 0.6827 / 2, 4)), float(st.t.ppf(0.975, 4))
    # 1. one time scale: the 5-window error bar covers the true K at the Student-t rates
    v = np.array([KF.k_blocks(tv(rng, n), 5) for _ in range(reps)])
    c68, c95 = np.mean(np.abs(v[:, 0] - K0) < t68 * v[:, 1]), np.mean(np.abs(v[:, 0] - K0) < t95 * v[:, 1])
    lo, hi = rate_band(0.6827, reps)
    check("kfluct error, one time scale: +-1.14 err (68% for 4 dof) covers the true K", lo <= c68 <= hi, f"{c68:.3f} in [{lo:.3f}, {hi:.3f}]")
    lo, hi = rate_band(0.95, reps)
    check("kfluct error, one time scale: +-2.78 err (95% for 4 dof) covers the true K", lo <= c95 <= hi, f"{c95:.3f} in [{lo:.3f}, {hi:.3f}]")
    ratio = math.sqrt((v[:, 1] ** 2).mean()) / v[:, 0].std(ddof=1)
    check("kfluct error, one time scale: rms err / actual scatter of K", 0.82 < ratio < 1.18, f"{ratio:.3f}")
    check("kfluct value, one time scale: mean K / true K", 0.99 < v[:, 0].mean() / K0 < 1.02, f"{v[:, 0].mean() / K0:.4f}")
    # 2. 20% of var(V) in a 100 ps mode: the error bar still describes the scatter of the 5-window K,
    #    but that K lies above the true (long-time) K: the window dependence the result file states
    recs = [tv(rng, n, slow_frac=0.2, tau_slow=1000.0) for _ in range(reps)]
    v = np.array([KF.k_blocks(d, 5) for d in recs])
    ratio = math.sqrt((v[:, 1] ** 2).mean()) / v[:, 0].std(ddof=1)
    own = np.mean(np.abs(v[:, 0] - v[:, 0].mean()) < t68 * v[:, 1])
    lo, hi = rate_band(0.6827, reps)
    check("kfluct error, slow mode: rms err / actual scatter of K", 0.80 < ratio < 1.20, f"{ratio:.3f}")
    check("kfluct error, slow mode: +-1.14 err covers the mean 5-window K", lo <= own <= hi, f"{own:.3f} in [{lo:.3f}, {hi:.3f}]")
    bias = v[:, 0].mean() / K0
    check("kfluct value, slow mode: the 5-window K lies above the true K (window dependence, 3 to 12%)", 1.03 < bias < 1.12, f"mean K / true K {bias:.4f}")
    print(f"[info] slow mode: coverage of the TRUE K by the 5-window error bar: 68% interval {np.mean(np.abs(v[:, 0] - K0) < t68 * v[:, 1]):.3f}, "
          f"95% interval {np.mean(np.abs(v[:, 0] - K0) < t95 * v[:, 1]):.3f} (lower than nominal because of the window dependence)")
    # The flag of the result file when the block criteria of adept_stats fail but the status is not
    # "drifting": half of var(V) in a 300 ps mode. Measured on 200 such records: 80 to 85% fail the
    # criteria without being called drifting (33 of 40 expected, binomial sd 2.4).
    n_crit, same = 0, True
    for _ in range(40):
        d = tv(rng, n, slow_frac=0.5, tau_slow=3000.0)
        f = kfluct_fields(d)
        rel = A.function_reliability(d, lambda x: k_direct(x[:, 0], x[:, 1]))
        status = f["convergence"]["status"]
        same = same and f["err_reliable"] == (bool(rel["err_reliable"]) and status != "drifting")
        n_crit += (not rel["err_reliable"]) and status != "drifting" and f["err_reliable"] is False
    check("kfluct flag, strong slow mode: not reliable when the block criteria of adept_stats fail, also without 'drifting'",
          same and n_crit >= 15, f"{n_crit} of 40 records fail the criteria without being called drifting; none of them is marked reliable")
    # 3. convergence curve on the same stationary records: flat within its noise. The first point is
    #    the mean of 2 short windows; first minus last scatters by about 10% of K per record. The
    #    check allows 4 standard deviations of the mean over 150 records.
    kf = lambda x: KF.k_fluct(x[:, 0], x[:, 1])  # noqa: E731
    curves = np.array([[c[1] for c in KF.window_mean_curve([kf(b) for b in np.array_split(d, 20)])] for d in recs[:150]])
    step = (curves[:, 0] - curves[:, -1]) / K0
    tol = 4 * step.std(ddof=1) / math.sqrt(len(step))
    check("kfluct curve, stationary records with a slow mode: first point minus last point is zero within its noise",
          abs(step.mean()) < tol and tol < 0.05, f"{100 * step.mean():+.2f}% of K (4 sd = {100 * tol:.2f}%)")
    spread = np.ptp(curves.mean(axis=0)) / K0
    check("kfluct curve, stationary records: the mean curve is flat (largest minus smallest point below 4% of K)", spread < 0.04, f"{100 * spread:.2f}%")
    # the construction used before the fix (K recomputed in 5 windows of the first fraction) on the same records, for the record
    oldc = np.array([[KF.k_blocks(d[:int(round(f * len(d)))], 5)[0] for f in (0.1, 1.0)] for d in recs[:150]])
    print(f"[info] the curve of the earlier construction on the same records: first minus last {100 * ((oldc[:, 0] - oldc[:, 1]) / K0).mean():+.1f}% of K")
    # 4. K rising 20% over the record: never 'drifting' together with 'error bar reliable'
    n_drift = n_both = 0
    for _ in range(120):
        f = kfluct_fields(tv(rng, n, k_rise=0.2))
        n_drift += f["convergence"]["status"] == "drifting"
        n_both += f["convergence"]["status"] == "drifting" and bool(f["err_reliable"])
    check("kfluct, K rising 20%: no record is 'drifting' and 'error bar reliable' at once", n_both == 0, f"{n_both} of {n_drift} drifting records")
    # about 62% are called drifting (75 of 120, binomial sd 5); 40 is far below that
    check("kfluct, K rising 20%: many records are called drifting (so the check above has cases)", n_drift >= 40, f"{n_drift} of 120")


# ---------------------------------------------------------------------------------- builder
def test_builder(tmp, mp):
    sys.path.insert(0, str(ROOT / "1.AmorphousGeneration"))
    import random
    import apg_meta
    # apply_seed prints an [INFO] or [WARN] line; that output is caught here. The checks themselves
    # are made after the block, so that their PASS/FAIL lines are printed like all the others.
    with contextlib.redirect_stdout(io.StringIO()):
        unseeded = apg_meta.apply_seed({}) is None
        rejected = apg_meta.apply_seed({"ADEPT_SEED": "abc"}) is None
        apg_meta.apply_seed({"ADEPT_SEED": mp[0]["SEED"]})
        d1 = [random.random() for _ in range(5)] + [random.randint(10000, 99999)] + list(np.random.random(3))
        apg_meta.apply_seed({"ADEPT_SEED": mp[0]["SEED"]})
        d2 = [random.random() for _ in range(5)] + [random.randint(10000, 99999)] + list(np.random.random(3))
        apg_meta.apply_seed({"ADEPT_SEED": mp[1]["SEED"]})
        d3 = [random.random() for _ in range(5)] + [random.randint(10000, 99999)] + list(np.random.random(3))
    check("builder: no ADEPT_SEED leaves the builder unseeded", unseeded)
    check("builder: non-numeric ADEPT_SEED rejected", rejected)
    check("builder: same seed gives the same random and numpy.random draws", d1 == d2)
    check("builder: another replica's seed gives different draws", d1 != d3)
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem

        def embed(seed):
            with contextlib.redirect_stdout(io.StringIO()):
                apg_meta.apply_seed({"ADEPT_SEED": seed} if seed else {})
            m = Chem.AddHs(Chem.MolFromSmiles("[3H]CC([3H])c1ccccc1"))
            AllChem.EmbedMolecule(m, apg_meta.seed_etkdg(AllChem.ETKDGv2()))
            return m.GetConformer().GetPositions()
        c1, c2, c3 = embed(mp[0]["SEED"]), embed(mp[0]["SEED"]), embed(mp[1]["SEED"])
        check("builder: same seed gives the same RDKit monomer conformer", np.array_equal(c1, c2))
        check("builder: another seed gives a different conformer", not np.allclose(c1, c3, atol=1e-3))
    except ImportError:
        print("[SKIP] RDKit not installed; conformer seeding not tested here")
    with contextlib.redirect_stdout(io.StringIO()):
        apg_meta.apply_seed({"ADEPT_SEED": mp[0]["SEED"]})
    apg_meta._FF.clear()
    apg_meta.note_forcefield("monomer", "Dreiding")
    pd_ = tmp / "proj" / "POLYMER_DATA"
    (pd_ / "MODEL" / "P9R1").mkdir(parents=True)
    (pd_ / "RESULTS").mkdir()
    apg_meta.write_builder_meta("P9R1", pd_ / "MODEL" / "P9R1")
    rm = pd_ / "RESULTS" / "run_meta.P9R1.json"
    rm.write_text(json.dumps({"pid": "P9R1", "base_pid": "P9", "replica": "1", "seed": mp[0]["SEED"], "engine": "lammps",
                              "force_field": "gaff2", "charge_method": "GASTEIGER", "code_commit": "x"}))
    old = os.environ.get("ADEPT_RUN_META")
    os.environ["ADEPT_RUN_META"] = str(rm)
    m9 = A.run_meta()
    check("builder: result meta keeps the requested force field and adds the one used",
          m9["force_field"] == "gaff2" and m9["force_field_used"] == "dreiding", str(m9))
    check("builder: result meta records the seed applied", m9["seed_applied"] == mp[0]["SEED"])
    rm2 = pd_ / "RESULTS" / "run_meta.P8.json"
    rm2.write_text(json.dumps({"pid": "P8", "engine": "lammps", "force_field": "gaff2", "charge_method": "GASTEIGER"}))
    os.environ["ADEPT_RUN_META"] = str(rm2)
    m8 = A.run_meta()
    check("builder: missing builder record gives empty fields, not an error", m8["force_field_used"] == "" and m8["seed_applied"] == "")
    if old is None:
        del os.environ["ADEPT_RUN_META"]
    else:
        os.environ["ADEPT_RUN_META"] = old
    # a run that fell back to Dreiding must not be averaged with GAFF2 runs
    fb = tmp / "fallback"
    for k, used, val in ((1, "gaff2", 1.00), (2, "gaff2", 1.02), (3, "dreiding", 1.20)):
        dd = fb / f"P9R{k}"
        dd.mkdir(parents=True)
        A.write_result(f"P9R{k}", "DENSITY", val, "g/cm3", err=0.01, meta={"engine": "lammps", "force_field": "gaff2",
                       "force_field_used": used, "charge_method": "GASTEIGER", "base_pid": "P9", "replica": str(k)}, directory=dd)
    run(AN / "collect_results.py", fb, "--out", fb / "out", cwd=tmp)
    e9 = {x["force_field"]: x for x in table(fb / "out" / "ADEPT2_ensemble.csv")}
    r9 = table(fb / "out" / "ADEPT2_results.csv")
    check("collect: Dreiding fallback run kept out of the GAFF2 ensemble",
          set(e9) == {"gaff2", "dreiding"} and e9["gaff2"]["n"] == "2" and abs(float(e9["gaff2"]["mean"]) - 1.01) < 1e-9 and e9["dreiding"]["n"] == "1",
          str({k: (v["n"], v["mean"]) for k, v in e9.items()}))
    check("collect: run table shows requested and used force field",
          any(x["force_field"] == "dreiding" and x["force_field_requested"] == "gaff2" for x in r9))


# ------------------------------------------------------------- collect_results on the series runs
def test_collect_series(tmp, mp, series):
    vals, true, _ = series
    r = run(AN / "collect_results.py", tmp / "runs", "--replicas", tmp / "map.csv", "--out", tmp / "out", cwd=tmp)
    runs = table(tmp / "out" / "ADEPT2_results.csv")
    ens = {x["base_pid"]: x for x in table(tmp / "out" / "ADEPT2_ensemble.csv")}
    dens = [x for x in runs if x["property"] == "DENSITY"]
    check("collect: 6 run rows, 2 ensemble rows", r.returncode == 0 and len(dens) == 6
          and len([x for x in table(tmp / "out" / "ADEPT2_ensemble.csv") if x["property"] == "DENSITY"]) == 2)
    check("collect: replica and seed from the map", dens[0]["base_pid"] == "P1" and dens[0]["replica"] == "1" and dens[0]["seed"] == mp[0]["SEED"])
    ens = {x["base_pid"]: x for x in table(tmp / "out" / "ADEPT2_ensemble.csv") if x["property"] == "DENSITY"}
    for b in true:
        v = np.array([vals[f"{b}R{k}"]["value"] for k in (1, 2, 3)])
        e = ens[b]
        ok = (abs(float(e["mean"]) - v.mean()) < 1e-7 and abs(float(e["std"]) - v.std(ddof=1)) < 1e-7
              and abs(float(e["sem"]) - v.std(ddof=1) / math.sqrt(3)) < 1e-7
              and abs(float(e["ci95"]) - 4.302653 * v.std(ddof=1) / math.sqrt(3)) < 1e-6 and e["n"] == "3")
        check(f"collect {b}: mean, std, sem, ci95 match a direct calculation", ok)
    # The p value is what ensemble_stats gives when it is told that the errors have 9 degrees of
    # freedom. (Before, the check was p > 0.05 with the errors taken as exact; the audit found it
    # failing for 3 of 20 seeds on correct code.)
    v1 = [vals[f"P1R{k}"]["value"] for k in (1, 2, 3)]
    e1 = [vals[f"P1R{k}"]["err_single"] for k in (1, 2, 3)]
    want = A.ensemble_stats(v1, e1, err_dof=[9, 9, 9])
    exact = A.ensemble_stats(v1, e1)
    check("collect P1: chi2_p allows for the 9 degrees of freedom of the single-run errors (value of ensemble_stats with err_dof)",
          abs(float(ens["P1"]["chi2_p"]) - want["chi2_p"]) < 1e-7 * max(want["chi2_p"], 1e-3) and "9 degrees of freedom" in ens["P1"]["chi2_p_method"]
          and (want["chi2_p"] == exact["chi2_p"] or abs(float(ens["P1"]["chi2_p"]) - exact["chi2_p"]) > 1e-9),
          f"p {ens['P1']['chi2_p']} (errors taken as exact: {exact['chi2_p']:.4g})")
    check("collect P1: chi2_red, weighted_mean, chi2_red_expected, err_single_rms, scatter_ratio are those of ensemble_stats",
          all(abs(float(ens["P1"][k]) - want[k]) < 1e-7 * abs(want[k]) for k in ("chi2_red", "weighted_mean", "chi2_red_expected", "err_single_rms", "scatter_ratio")))
    # no real scatter: p is uniform, so it is below 0.001 for 1 record set in 1000
    check("collect P1: scatter explained by single-run errors", float(ens["P1"]["chi2_p"]) > 0.001, f"p {ens['P1']['chi2_p']}, ratio {ens['P1']['scatter_ratio']}")
    check("collect P2: scatter not explained (true sample differences)", float(ens["P2"]["chi2_p"]) < 0.001 and float(ens["P2"]["scatter_ratio"]) > 10,
          f"p {ens['P2']['chi2_p']}, ratio {ens['P2']['scatter_ratio']}")
    nconv = sum(vals[f"P1R{k}"]["converged"] == "converged" for k in (1, 2, 3))
    nrel = sum(bool(vals[f"P1R{k}"]["err_reliable"]) and vals[f"P1R{k}"]["converged"] != "drifting" for k in (1, 2, 3))
    check("collect: n_converged counted", ens["P1"]["n_converged"] == str(nconv))
    check("collect: n_err_reliable counted from the files", ens["P1"]["n_err_reliable"] == str(nrel), f"{ens['P1']['n_err_reliable']} of 3")
    check("collect: err_dof, valid and record_ps in the run table", all(x["err_dof"] == "9" and x["valid"] == "yes" and x["record_ps"] == "3600" for x in dens))
    # without the map, each PID is its own ensemble of one
    run(AN / "collect_results.py", tmp / "runs", "--out", tmp / "out2", cwd=tmp)
    e2 = [x for x in table(tmp / "out2" / "ADEPT2_ensemble.csv") if x["property"] == "DENSITY"]
    check("collect: no map -> 6 ensembles of one, blank errors", len(e2) == 6 and all(x["n"] == "1" and x["sem"] == "" for x in e2))
    # a root given twice must not double the rows
    run(AN / "collect_results.py", tmp / "runs", tmp / "runs", "--replicas", tmp / "map.csv", "--out", tmp / "out3", cwd=tmp)
    t3 = table(tmp / "out3" / "ADEPT2_results.csv")
    check("collect: a folder given twice is counted once", len([x for x in t3 if x["property"] == "DENSITY"]) == 6 and all(x["duplicate"] == "" for x in t3))
    check("collect: empty folder is an error", run(AN / "collect_results.py", tmp / "out2" / "none", ok=False, cwd=tmp).returncode != 0)


# -------------------------------------------------- collect_results rules on hand-made result files
META = {"engine": "lammps", "force_field": "gaff2", "charge_method": "GASTEIGER"}


def wr(folder, pid, value, prop="DENSITY", units="g/cm3", err=0.01, meta=None, **kw):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    return A.write_result(pid, prop, value, units, err=err, meta=dict(META) if meta is None else meta, directory=folder, **kw)


def five(root, vals=(1.00, 1.01, 1.02, 1.03, 1.05), base="P1", **kw):
    for k, v in enumerate(vals, 1):
        wr(Path(root) / f"{base}R{k}", f"{base}R{k}", v, meta=dict(META, base_pid=base, replica=str(k)), **kw)


def ens_of(out, **match):
    rows = [x for x in table(Path(out) / "ADEPT2_ensemble.csv") if all(x[k] == v for k, v in match.items())]
    return rows


def test_collect_rules(tmp):
    c = tmp / "rules"
    old_cols = ["pid", "base_pid", "replica", "property", "value", "err_single", "units", "converged", "err_reliable",
                "engine", "force_field", "charge_method", "seed", "force_field_requested", "seed_applied", "file"]
    old_ens = ["base_pid", "property", "engine", "force_field", "charge_method", "n", "mean", "std", "sem", "ci95",
               "err_single_rms", "scatter_ratio", "chi2_red", "chi2_p", "n_converged", "n_err_reliable", "units"]

    # --- plain case, columns
    five(c / "plain")
    rc, out = collect(c / "plain", "--out", c / "plain_out", "--strict")
    e = ens_of(c / "plain_out")
    with open(c / "plain_out" / "ADEPT2_results.csv") as fh:
        head_r = fh.readline().strip().split(",")
    with open(c / "plain_out" / "ADEPT2_ensemble.csv") as fh:
        head_e = fh.readline().strip().split(",")
    check("collect: five clean runs: exit status 0 even with --strict, no warning", rc == 0 and "[WARN]" not in out and len(e) == 1, out[-200:])
    check("collect: the columns of the first version come first, unchanged; new columns after them",
          head_r[:16] == old_cols and head_e[:17] == old_ens
          and head_r[16:] == ["charge_method_applied", "valid", "err_dof", "meta_source", "record_ps", "seed_check", "duplicate"]
          and head_e[17:] == ["charge_method_applied", "labeled", "n_invalid", "n_expected", "n_missing", "n_elsewhere",
                              "weighted_mean", "chi2_red_expected", "chi2_p_method", "flags"])
    v = np.array([1.00, 1.01, 1.02, 1.03, 1.05])
    check("collect: five runs: n 5, mean, sem, ci95", e[0]["n"] == "5" and abs(float(e[0]["mean"]) - v.mean()) < 1e-9
          and abs(float(e[0]["sem"]) - v.std(ddof=1) / math.sqrt(5)) < 1e-9 and abs(float(e[0]["ci95"]) - 2.7764451 * v.std(ddof=1) / math.sqrt(5)) < 1e-8)
    check("collect: without err_dof the errors are taken as exact and the table says so",
          "taken as exact" in e[0]["chi2_p_method"] and abs(float(e[0]["chi2_p"]) - A.ensemble_stats(v, [0.01] * 5)["chi2_p"]) < 1e-9
          and abs(float(e[0]["chi2_red"]) - ((v - v.mean()) ** 2).sum() / 0.01 ** 2 / 4) < 1e-6)
    check("collect: ADEPT2_skipped.csv is written, with only its header when nothing was skipped",
          (c / "plain_out" / "ADEPT2_skipped.csv").read_text().split() == ["file,pid,property,reason"])

    # --- the same run twice (ensemble-collector/EC-3)
    shutil.copytree(c / "plain", c / "dup" / "a")
    shutil.copytree(c / "plain", c / "dup" / "b")
    rc, out = collect(c / "dup", "--out", c / "dup_out")
    e = ens_of(c / "dup_out")
    rows = table(c / "dup_out" / "ADEPT2_results.csv")
    sk = table(c / "dup_out" / "ADEPT2_skipped.csv")
    check("collect, identical copies: counted once (n 5, same sem as without the copies), exit status 0",
          rc == 0 and e[0]["n"] == "5" and abs(float(e[0]["sem"]) - v.std(ddof=1) / math.sqrt(5)) < 1e-9 and len(rows) == 5, f"n {e[0]['n']}")
    check("collect, identical copies: one WARNING, rows and ensemble flagged, copies listed as skipped",
          out.count("[WARN]") == 1 and "found in more than one file" in out and e[0]["flags"] == "duplicates"
          and all(x["duplicate"] == "2 identical copies, counted once" for x in rows) and len(sk) == 5
          and all("identical copy of" in x["reason"] and x["property"] == "DENSITY" for x in sk) and "Skipped files (5)" in out)
    rc, out = collect(c / "dup", "--out", c / "dup_out2", "--strict")
    check("collect, identical copies: --strict turns the warning into exit status 2, tables still written",
          rc == 2 and "[STRICT]" in out and (c / "dup_out2" / "ADEPT2_ensemble.csv").exists())
    shutil.copytree(c / "plain", c / "rerun" / "a")
    newer = wr(c / "rerun" / "new" / "P1R1", "P1R1", 1.20, meta=dict(META, base_pid="P1", replica="1"))
    older = c / "rerun" / "a" / "P1R1" / "P1R1_DENSITY.result.json"
    os.utime(older, (1_700_000_000, 1_700_000_000))
    os.utime(newer, (1_800_000_000, 1_800_000_000))
    rc, out = collect(c / "rerun", "--out", c / "rerun_out")
    check("collect, copies that disagree: [ERROR] naming both files, exit status 1, no table written",
          rc == 1 and "[ERROR]" in out and str(older) in out and str(newer) in out and not (c / "rerun_out").exists(), out[:120])
    rc, out = collect(c / "rerun", "--out", c / "rerun_out", "--allow-duplicates")
    e = ens_of(c / "rerun_out")
    rows = {x["pid"]: x for x in table(c / "rerun_out" / "ADEPT2_results.csv")}
    v2 = np.array([1.20, 1.01, 1.02, 1.03, 1.05])
    check("collect, --allow-duplicates: the newest file is used, n 5, row flagged, exit status 0 with a WARNING",
          rc == 0 and e[0]["n"] == "5" and abs(float(e[0]["mean"]) - v2.mean()) < 1e-9 and rows["P1R1"]["value"] == "1.2"
          and rows["P1R1"]["duplicate"] == "newest of 2 files that disagree" and rows["P1R1"]["file"] == str(newer)
          and "[WARN]" in out and e[0]["flags"] == "duplicates", f"mean {e[0]['mean']}")
    os.utime(older, (1_900_000_000, 1_900_000_000))
    rc, out = collect(c / "rerun", "--out", c / "rerun_out3", "--allow-duplicates")
    check("collect, --allow-duplicates: 'newest' is by modification time", table(c / "rerun_out3" / "ADEPT2_results.csv")[0]["value"] == "1"
          and table(c / "rerun_out3" / "ADEPT2_skipped.csv")[0]["file"] == str(newer))

    # --- what may be averaged with what: every part of the key (test-suite-critic/F4, EC-4, contract C8)
    g = c / "key"
    wr(g / "d1", "A1", 1.00, meta=dict(META, base_pid="PA", replica="1"))
    wr(g / "d2", "A2", 1.02, meta=dict(META, base_pid="PA", replica="2"))
    wr(g / "k1", "A1", 3.00, prop="KFLUCT", units="GPa", err=0.1, meta=dict(META, base_pid="PA", replica="1"))
    wr(g / "k2", "A2", 3.40, prop="KFLUCT", units="GPa", err=0.1, meta=dict(META, base_pid="PA", replica="2"))
    wr(g / "resp", "A3", 1.10, meta=dict(META, charge_method="RESP", base_pid="PA", replica="3"))
    wr(g / "omm", "A4", 1.20, meta=dict(META, engine="openmm", base_pid="PA", replica="4"))
    wr(g / "zero", "A5", 1.30, meta=dict(META, base_pid="PA", replica="5", charge_method_applied="zero"))
    wr(g / "rdk", "A6", 1.40, meta=dict(META, base_pid="PA", replica="6", charge_method_applied="rdkit_gasteiger"))
    wr(g / "si", "A7", 1500.0, units="kg/m3", meta=dict(META, base_pid="PA", replica="7"))
    wr(g / "drei", "A8", 1.60, meta=dict(META, base_pid="PA", replica="8", force_field_used="dreiding"))
    wr(g / "other", "B1", 1.70, meta=dict(META, base_pid="PB", replica="1"))
    rc, out = collect(g, "--out", c / "key_out")
    ek = table(c / "key_out" / "ADEPT2_ensemble.csv")
    got = sorted((x["base_pid"], x["property"], x["engine"], x["force_field"], x["charge_method"], x["charge_method_applied"], x["units"],
                  x["n"], f"{float(x['mean']):g}") for x in ek)
    want = sorted([("PA", "DENSITY", "lammps", "gaff2", "GASTEIGER", "", "g/cm3", "2", "1.01"),
                   ("PA", "KFLUCT", "lammps", "gaff2", "GASTEIGER", "", "GPa", "2", "3.2"),
                   ("PA", "DENSITY", "lammps", "gaff2", "RESP", "", "g/cm3", "1", "1.1"),
                   ("PA", "DENSITY", "openmm", "gaff2", "GASTEIGER", "", "g/cm3", "1", "1.2"),
                   ("PA", "DENSITY", "lammps", "gaff2", "GASTEIGER", "zero", "g/cm3", "1", "1.3"),
                   ("PA", "DENSITY", "lammps", "gaff2", "GASTEIGER", "rdkit_gasteiger", "g/cm3", "1", "1.4"),
                   ("PA", "DENSITY", "lammps", "gaff2", "GASTEIGER", "", "kg/m3", "1", "1500"),
                   ("PA", "DENSITY", "lammps", "dreiding", "GASTEIGER", "", "g/cm3", "1", "1.6"),
                   ("PB", "DENSITY", "lammps", "gaff2", "GASTEIGER", "", "g/cm3", "1", "1.7")])
    check("collect: runs are averaged only within one base PID, property, engine, force field, charge method, applied charge scheme and units",
          got == want, f"{len(got)} groups")
    check("collect: different units are never averaged together; the split is a WARNING and a flag",
          "PA DENSITY: the runs fall into 7 groups" in out and all("split" in x["flags"] for x in ek if x["base_pid"] == "PA" and x["property"] == "DENSITY")
          and all(x["flags"] == "" for x in ek if x["property"] == "KFLUCT" or x["base_pid"] == "PB"), out[:100])
    check("collect: the run table lists the applied charge scheme", sorted(x["charge_method_applied"] for x in table(c / "key_out" / "ADEPT2_results.csv"))[-2:] == ["rdkit_gasteiger", "zero"])

    # --- count columns with mixed statuses (EC-7, result-io-cli/F1)
    g = c / "counts"
    cases = (("converged", True), ("drifting", True), ("undetermined", True), ("drifting", False), ("converged", False), ("undetermined", None))
    for k, (status, rel) in enumerate(cases, 1):
        wr(g / f"r{k}", f"C{k}", 1.0 + 0.01 * k, meta=dict(META, base_pid="PC", replica=str(k)), err_reliable=rel, convergence={"status": status})
    rc, out = collect(g, "--out", c / "counts_out")
    e = ens_of(c / "counts_out")[0]
    check("collect: n_converged counts only 'converged' (2 of 6)", e["n_converged"] == "2" and e["n"] == "6")
    check("collect: n_err_reliable counts reliable and not drifting (2 of 6; 3 files say reliable, one of them is drifting)", e["n_err_reliable"] == "2")
    check("collect: the run table still shows each file's own flag", [x["err_reliable"] for x in table(c / "counts_out" / "ADEPT2_results.csv")] == ["yes", "yes", "yes", "no", "no", ""])

    # --- unequal errors and degrees of freedom reach ensemble_stats (EC-7, convergence-derived/F3)
    g = c / "errs"
    vv, ee, dd = [1.00, 1.03, 1.01, 1.08], [0.01, 0.02, 0.005, 0.04], [9, 9, 4, None]
    for k in range(4):
        wr(g / f"r{k}", f"E{k}", vv[k], err=ee[k], err_dof=dd[k], meta=dict(META, base_pid="PE", replica=str(k)))
    rc, out = collect(g, "--out", c / "errs_out")
    e = ens_of(c / "errs_out")[0]
    want = A.ensemble_stats(vv, ee, err_dof=dd)
    check("collect: unequal errors: err_single_rms, scatter_ratio, chi2_red, chi2_p, weighted_mean equal ensemble_stats with the per-run err_dof",
          all(abs(float(e[k]) - want[k]) < 1e-7 * abs(want[k]) for k in ("err_single_rms", "scatter_ratio", "chi2_red", "chi2_p", "weighted_mean", "chi2_red_expected", "mean", "std"))
          and e["chi2_p_method"] == want["chi2_p_method"] and "4/9" in e["chi2_p_method"], f"chi2_red {e['chi2_red']}, p {e['chi2_p']}")
    rms = math.sqrt(np.mean(np.square(ee)))
    w = 1 / np.square(ee)
    wm = (w * vv).sum() / w.sum()
    check("collect: unequal errors: rms error, weighted mean and chi2_red against formulas written out here",
          near(e["err_single_rms"], rms) and near(e["weighted_mean"], wm)
          and near(e["chi2_red"], (w * (np.array(vv) - wm) ** 2).sum() / 3) and near(e["scatter_ratio"], np.std(vv, ddof=1) / rms),
          f"rms {e['err_single_rms']}, weighted mean {e['weighted_mean']}, chi2_red {e['chi2_red']}")
    rc, out = collect(g / "r3", g / "r1", g / "r2", g / "r0", "--out", c / "errs_out_b")
    eb = ens_of(c / "errs_out_b")[0]
    check("collect: the ensemble row does not depend on the order in which the files are found (same chi2_p, same every column)",
          rc == 0 and eb == e and [x["pid"] for x in table(c / "errs_out_b" / "ADEPT2_results.csv")] == ["E3", "E1", "E2", "E0"], f"p {eb['chi2_p']} and {e['chi2_p']}")
    wr(g / "noerr", "E9", 1.05, err=None, meta=dict(META, base_pid="PE", replica="9"))
    rc, out = collect(g, "--out", c / "errs_out2")
    e = ens_of(c / "errs_out2")[0]
    check("collect: one run without an error bar: mean and sem of all five, no chi-square", e["n"] == "5" and e["chi2_p"] == "" and e["err_single_rms"] == "" and e["sem"] != "")

    # --- files written before valid and err_dof existed are still read (schema adept2-result-1)
    g = c / "oldfiles"
    for k, (val, method, det) in enumerate(((3.0, "standard error of 5 blocks", {}), (3.2, "standard error of 5 blocks", {}),
                                            (3.1, "jackknife over 10 blocks", {})), 1):
        (g / f"r{k}").mkdir(parents=True)
        (g / f"r{k}" / f"O{k}_KFLUCT.result.json").write_text(json.dumps({
            "schema": "adept2-result-1", "pid": f"O{k}", "property": "KFLUCT", "value": val, "units": "GPa", "err_single": 0.1,
            "err_method": method, "err_reliable": True, "converged": "undetermined", "details": det,
            "meta": dict(META, base_pid="PO", replica=str(k), seed="5", seed_applied="5")}))
    (g / "r4").mkdir()
    (g / "r4" / "O4_KFLUCT.result.json").write_text(json.dumps({
        "schema": "adept2-result-1", "pid": "O4", "property": "KFLUCT", "value": None, "units": "GPa", "err_single": None,
        "meta": dict(META, base_pid="PO", replica="4")}))
    rc, out = collect(g, "--out", c / "old_out")
    rows = table(c / "old_out" / "ADEPT2_results.csv")
    e = ens_of(c / "old_out")[0]
    check("collect: older result files are read; err_dof from the wording of err_method (5 blocks -> 4, jackknife over 10 -> 9)",
          rc == 0 and [x["err_dof"] for x in rows] == ["4", "4", "9", ""] and [x["valid"] for x in rows] == ["yes", "yes", "yes", "no"]
          and "4/9 degrees of freedom" in e["chi2_p_method"])
    check("collect: an older file with value null is an invalid run: listed, left out of the mean, counted in n_invalid, WARNING",
          e["n"] == "3" and e["n_invalid"] == "1" and abs(float(e["mean"]) - 3.1) < 1e-9 and rows[3]["value"] == "" and "O4 KFLUCT" in out
          and e["flags"] == "invalid" and "(1 invalid)" in out)
    check("collect: seed equal to seed_applied -> seed_check ok, no seed WARNING", [x["seed_check"] for x in rows] == ["ok", "ok", "ok", ""] and "seed check" not in out)

    # --- invalid result written by the current code (contract C3)
    shutil.copytree(c / "plain", c / "inv")
    wr(c / "inv" / "P1R5", "P1R5", float("nan"), meta=dict(META, base_pid="P1", replica="5"))
    rc, out = collect(c / "inv", "--out", c / "inv_out")
    e = ens_of(c / "inv_out")[0]
    rows = {x["pid"]: x for x in table(c / "inv_out" / "ADEPT2_results.csv")}
    check("collect: a run with valid false: n 4, n_invalid 1, mean of the four valid runs, row with valid = no and a blank value",
          rc == 0 and e["n"] == "4" and e["n_invalid"] == "1" and abs(float(e["mean"]) - 1.015) < 1e-9 and rows["P1R5"]["valid"] == "no"
          and rows["P1R5"]["value"] == "" and out.count("[WARN]") == 1 and "valid = no" in out)
    # "valid": false counts even when the file holds a number (a producer that withdrew its value)
    j = json.loads((c / "plain" / "P1R4" / "P1R4_DENSITY.result.json").read_text())
    j.update(value=9.9, valid=False)
    (c / "inv" / "P1R4" / "P1R4_DENSITY.result.json").write_text(json.dumps(j))
    rc, out = collect(c / "inv", "--out", c / "inv_out3")
    e = ens_of(c / "inv_out3")[0]
    rows = {x["pid"]: x for x in table(c / "inv_out3" / "ADEPT2_results.csv")}
    check("collect: a file with a number and \"valid\": false is an invalid run too: n 3, n_invalid 2, its number is neither averaged nor listed",
          rc == 0 and (e["n"], e["n_invalid"]) == ("3", "2") and abs(float(e["mean"]) - 1.01) < 1e-9 and rows["P1R4"]["valid"] == "no"
          and rows["P1R4"]["value"] == "" and "9.9" not in (c / "inv_out3" / "ADEPT2_results.csv").read_text(), f"n {e['n']}, mean {e['mean']}")
    shutil.rmtree(c / "inv" / "P1R1")
    shutil.rmtree(c / "inv" / "P1R2")
    shutil.rmtree(c / "inv" / "P1R3")
    shutil.rmtree(c / "inv" / "P1R4")
    rc, out = collect(c / "inv", "--out", c / "inv_out2")
    e = ens_of(c / "inv_out2")
    check("collect: a group with only an invalid run gives a row with n 0 and a blank mean", rc == 0 and len(e) == 1 and e[0]["n"] == "0" and e[0]["mean"] == "" and e[0]["n_invalid"] == "1")

    # --- files that are not result files do not stop the collector (contract C5)
    shutil.copytree(c / "plain", c / "bad")
    (c / "bad" / "x").mkdir()
    (c / "bad" / "x" / "PX_DENSITY.result.json").write_text('{"schema": "adept2-result-1", "pid": 12, "property": "DENSITY", "value": "a"}')
    (c / "bad" / "x" / "PY_DENSITY.result.json").write_text("not json")
    (c / "bad" / "x" / "PZ_DENSITY.result.json").write_text('{"schema": "other", "pid": "PZ", "property": "DENSITY", "value": 1}')
    (c / "bad" / "x" / "PW_DENSITY.result.json").write_text(json.dumps({"schema": "adept2-result-1", "pid": "PW", "property": "DENSITY", "value": 1.0,
                                                                          "meta": {"engine": None, "force_field": 3, "code_commit_resumed": ["a", "b"]}}))
    rc, out = collect(c / "bad", "--out", c / "bad_out")
    sk = table(c / "bad_out" / "ADEPT2_skipped.csv")
    e = ens_of(c / "bad_out", base_pid="P1")
    check("collect: three unusable files: skipped with a WARNING each, listed in ADEPT2_skipped.csv, the rest collected, exit status 0",
          rc == 0 and clean(out) and len(sk) == 3 and out.count("[WARN] skipped") == 3 and e[0]["n"] == "5" and "Skipped files (3)" in out
          and sorted(Path(x["file"]).name[:2] for x in sk) == ["PX", "PY", "PZ"] and all(x["reason"] for x in sk), out[:100])
    check("collect: a meta block with null, a number and a list is read as text, not a crash",
          ens_of(c / "bad_out", base_pid="PW")[0]["force_field"] == "3" and ens_of(c / "bad_out", base_pid="PW")[0]["engine"] == "")
    (c / "allbad").mkdir()
    (c / "allbad" / "PY_DENSITY.result.json").write_text("not json")
    rc, out = collect(c / "allbad", "--out", c / "allbad_out")
    check("collect: only unusable files: [ERROR], exit status 1", rc == 1 and "[ERROR] no usable" in out)

    # --- roots (EC-5a)
    rc, out = collect(c / "plain" / "P1R1", c / "plain" / "P1R2", c / "plain" / "P1R_3", c / "plain" / "P1R4", "--out", c / "roots_out")
    e = ens_of(c / "roots_out")[0]
    check("collect: a ROOT that does not exist is a WARNING naming it (n 3 from the roots that exist)",
          rc == 0 and e["n"] == "3" and out.count("[WARN]") == 1 and f"ROOT {c / 'plain' / 'P1R_3'} does not exist" in out)
    (c / "emptyroot").mkdir()
    rc, out = collect(c / "plain", c / "emptyroot", "--out", c / "roots_out2", "--strict")
    check("collect: a ROOT without result files is a WARNING (exit status 2 with --strict)", rc == 2 and "holds no *.result.json" in out)

    # --- replica map: missing replicas, PIDs not in the map (EC-5b)
    m5 = tmp / "map5.csv"
    m5.write_text("PID,BASE_PID,REPLICA,SEED\n" + "".join(f"P1R{k},P1,{k},\n" for k in range(1, 6)) + "P2R1,P2,1,\nP2R2,P2,2,\n")
    five(c / "three", vals=(1.00, 1.01, 1.02))
    wr(c / "three" / "QQ", "QQ", 2.0)
    rc, out = collect(c / "three", "--replicas", m5, "--out", c / "three_out")
    e = ens_of(c / "three_out", base_pid="P1")[0]
    check("collect, map with 5 replicas and 3 results: n 3, n_expected 5, n_missing 2, n_elsewhere 0, flag",
          rc == 0 and (e["n"], e["n_expected"], e["n_missing"], e["n_elsewhere"], e["flags"]) == ("3", "5", "2", "0", "missing"), str(e["flags"]))
    check("collect, missing replicas: a WARNING names them", "P1 DENSITY: 2 of the 5 replicas in the map have no result file: P1R4 (replica 4), P1R5 (replica 5)" in out)
    check("collect, a polymer of the map without any result: WARNING", "P2: none of the 2 replicas in the map has a result file" in out)
    q = ens_of(c / "three_out", base_pid="QQ")[0]
    check("collect, a PID that is not in the map: WARNING, own group, flag, no expected count",
          "1 PID(s) with results are not in the replica map" in out and "QQ" in out and q["flags"] == "not_in_map" and q["n_expected"] == "")

    # --- runs without labels (EC-5c)
    five(c / "blank", vals=(1.00, 1.01, 1.02, 1.03))
    wr(c / "blank" / "P1R5", "P1R5", 1.05, meta={k: "" for k in A.META_KEYS + A.BUILDER_KEYS} | {"meta_source": "none"})
    rc, out = collect(c / "blank", "--replicas", m5, "--out", c / "blank_out")
    lab = ens_of(c / "blank_out", base_pid="P1", labeled="yes")[0]
    unl = ens_of(c / "blank_out", base_pid="P1", labeled="no")[0]
    check("collect, a run without labels: never merged with labeled runs (n 4 and n 1), reported in a WARNING",
          rc == 0 and lab["n"] == "4" and unl["n"] == "1" and abs(float(lab["mean"]) - 1.015) < 1e-9
          and "1 result file(s) carry no run labels" in out and "P1R5 DENSITY" in out, f"{lab['n']} + {unl['n']}")
    check("collect, a run without labels: counted as 'elsewhere' for the labeled group; n + n_invalid + n_missing + n_elsewhere = n_expected",
          (lab["n_expected"], lab["n_missing"], lab["n_elsewhere"]) == ("5", "0", "1") and (unl["n_missing"], unl["n_elsewhere"]) == ("0", "4")
          and "unlabeled" in unl["flags"] and "split" in lab["flags"] and "unlabeled" not in lab["flags"])
    # a labeled group whose labels happen to be blank except meta_source "env" stays apart from "none"
    wr(c / "blank2" / "a", "U1", 1.0, meta={"meta_source": "none"})
    wr(c / "blank2" / "b", "U2", 1.2, meta={"engine": "lammps", "meta_source": "none", "base_pid": "U1"})
    wr(c / "blank2" / "c", "U3", 1.4, meta={"engine": "lammps", "meta_source": "env", "base_pid": "U1"})
    rc, out = collect(c / "blank2", "--out", c / "blank2_out")
    check("collect: meta_source 'none' decides 'labeled', also when a label is filled in",
          sorted((x["labeled"], x["engine"], x["n"]) for x in ens_of(c / "blank2_out", base_pid="U1")) == [("no", "", "1"), ("no", "lammps", "1"), ("yes", "lammps", "1")])

    # --- seed in the run record against the builder record
    g = c / "seed"
    for k, (s, sa) in enumerate((("11", "11"), ("12", "12"), ("13", "99"), ("14", ""), ("", "")), 1):
        wr(g / f"r{k}", f"S{k}", 1.0 + 0.01 * k, meta=dict(META, base_pid="PS", replica=str(k), seed=s, seed_applied=sa))
    rc, out = collect(g, "--out", c / "seed_out")
    rows = table(c / "seed_out" / "ADEPT2_results.csv")
    check("collect: seed_check column: ok, differs, not_applied, empty", [x["seed_check"] for x in rows] == ["ok", "ok", "differs", "not_applied", ""])
    check("collect: a seed the builder did not apply or changed: one WARNING each kind, flag on the ensemble row, runs still averaged (n 5)",
          out.count("[WARN] seed check") == 2 and "S3 DENSITY (seed 13, applied 99)" in out and "S4 DENSITY (seed 14, applied none)" in out
          and ens_of(c / "seed_out")[0]["flags"] == "seed" and ens_of(c / "seed_out")[0]["n"] == "5")
    ms = tmp / "map_seed.csv"
    ms.write_text("PID,BASE_PID,REPLICA,SEED\nS1,PS,1,777\nS2,PS,2,12\nS4,PS,4,\nS5,PS,5,\n")
    rc, out = collect(g, "--replicas", ms, "--out", c / "seed_out2")
    rows = table(c / "seed_out2" / "ADEPT2_results.csv")
    check("collect: the seed of the map is compared with the seed applied too (map 777, applied 11 -> differs)",
          rows[0]["seed"] == "777" and rows[0]["seed_check"] == "differs" and rows[1]["seed_check"] == "ok" and rows[4]["seed"] == "")
    check("collect: a blank seed in the map leaves the seed of the run record in place", rows[3]["seed"] == "14" and rows[3]["seed_check"] == "not_applied")

    # --- record length (gaps: runs of different record length averaged together)
    g = c / "length"
    for k, ps in enumerate((7200.0, 7200.0, 6600.0), 1):
        wr(g / f"r{k}", f"L{k}", 1.0 + 0.01 * k, meta=dict(META, base_pid="PL", replica=str(k)), details={"record_ps": ps})
    rc, out = collect(g, "--out", c / "len_out", "--strict")
    check("collect: record lengths within 10% (6600 and 7200 ps): no WARNING", rc == 0 and "[WARN]" not in out and ens_of(c / "len_out")[0]["flags"] == "")
    wr(g / "r4", "L4", 1.04, meta=dict(META, base_pid="PL", replica="4"), details={"record_ps": 6500.0})
    rc, out = collect(g, "--out", c / "len_out2", "--strict")
    e = ens_of(c / "len_out2")[0]
    check("collect: record lengths differing by more than 10% (6500 and 7200 ps): WARNING, flag, still averaged (n 4), exit status 2 with --strict",
          rc == 2 and "record lengths differ by more than 10%" in out and "6500 to 7200 ps" in out and e["flags"] == "record_length" and e["n"] == "4"
          and [x["record_ps"] for x in table(c / "len_out2" / "ADEPT2_results.csv")] == ["7200", "7200", "6600", "6500"])

    # --- replica map read as the run side reads it (pipeline-seeding/F6, contract C7)
    def with_map(text, name, src=c / "plain"):
        m = tmp / name
        m.write_bytes(text.encode("utf-8"))
        return collect(src, "--replicas", m, "--out", c / (name + "_out")) + (c / (name + "_out"),)

    rows5 = "".join(f"P1R{k},PX,{k},{100 + k}\n" for k in range(1, 6))
    rc, out, o = with_map("﻿pid , Base_PID,replica,seed\r\n" + rows5.replace(",", " , ").replace("\n", "\r\n"), "map_fmt.csv")
    r0 = table(o / "ADEPT2_results.csv")[0] if rc == 0 else {}
    check("collect, map with BOM, CRLF, lower-case header and spaces: read (base PX, replica 1, seed 101)",
          rc == 0 and (r0.get("base_pid"), r0.get("replica"), r0.get("seed")) == ("PX", "1", "101"), out[:100])
    check("collect: a map that names another base polymer than the run record: the map is used and a WARNING says so for each file",
          out.count("the replica map says base PX") == 5 and "the run record in" in out and "says base P1, replica 1. The map is used" in out)
    rc, out, o = with_map('SEED,"REPLICA","BASE_PID",PID\n' + "".join(f'{100 + k},{k},"PX","P1R{k}"\n' for k in range(1, 6)), "map_order.csv")
    r0 = table(o / "ADEPT2_results.csv")[0] if rc == 0 else {}
    check("collect, map with the columns in another order and quoted cells: read by column name",
          rc == 0 and (r0.get("base_pid"), r0.get("replica"), r0.get("seed")) == ("PX", "1", "101"))
    rc, out, o = with_map("PID,BASE_PID,REPLICA\n" + "".join(f"P1R{k},PX,{k}\n" for k in range(1, 6)), "map_noseed.csv")
    check("collect, map without a SEED column: accepted, seed from the run record", rc == 0 and ens_of(o)[0]["base_pid"] == "PX")
    rc, out, o = with_map(rows5, "map_nohead.csv")
    check("collect, map without the header line: [ERROR] with a message, no traceback, exit status 1",
          rc == 1 and "must name the columns PID, BASE_PID and REPLICA" in out and clean(out) and not o.exists())
    rc, out, o = with_map("PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R1,P9,1,999\n", "map_dup.csv")
    check("collect, map with a PID listed twice with different values: [ERROR], exit status 1", rc == 1 and "P1R1 is listed twice" in out and clean(out))
    rc, out, o = with_map("PID,BASE_PID,REPLICA,SEED\n" + rows5 + rows5, "map_same.csv")
    check("collect, map with the same rows twice: accepted", rc == 0 and ens_of(o)[0]["n"] == "5")
    rc, out = collect(c / "plain", "--replicas", tmp / "no_such_map.csv", "--out", c / "nomap_out")
    check("collect, a map named on the command line that does not exist: [ERROR], exit status 1", rc == 1 and "cannot be read" in out and clean(out))
    g = c / "numeric"
    wr(g / "a", "0012", 1.00)
    wr(g / "b", "12", 1.10)
    wr(g / "c", "1e1", 1.20)
    wr(g / "d", "10", 1.30)
    mn = tmp / "map_num.csv"
    mn.write_text("PID,BASE_PID,REPLICA,SEED\n0012,A,1,\n12,B,1,\n10,C,1,\n")
    rc, out = collect(g, "--replicas", mn, "--out", c / "num_out")
    got = {x["pid"]: x["base_pid"] for x in table(c / "num_out" / "ADEPT2_results.csv")}
    check("collect: PIDs are exact text: 0012 and 12 are different runs, 1e1 is not 10",
          rc == 0 and got == {"0012": "A", "12": "B", "1e1": "1e1", "10": "C"} and len(ens_of(c / "num_out")) == 4 and "[ERROR]" not in out, str(got))
    wr(g / "e", "12", 1.15)
    rc, out = collect(g, "--out", c / "num_out2")
    check("collect: two files of PID 12 that disagree are an ERROR; the file of PID 0012 is not part of it", rc == 1 and "12 DENSITY" in out and "0012" not in out.split("disagree:")[1])

    # --- the default map: replicas.csv in the current folder
    w = tmp / "cwd"
    w.mkdir()
    shutil.copytree(c / "plain", w / "data")
    (w / "replicas.csv").write_text("PID,BASE_PID,REPLICA,SEED\n" + "".join(f"P1R{k},PD,{k},\n" for k in range(1, 7)))
    r = run(AN / "collect_results.py", "data", cwd=w)
    e = table(w / "data" / "ADEPT2_ensemble.csv")
    check("collect: replicas.csv in the current folder is used by default (and the tables go to the first ROOT)",
          r.returncode == 0 and e[0]["base_pid"] == "PD" and (e[0]["n_expected"], e[0]["n_missing"]) == ("6", "1") and "replica map replicas.csv: 6 PIDs" in r.stdout)
    shutil.copy(ROOT / "replicas.csv", w / "replicas.csv")
    r = run(AN / "collect_results.py", "data", "--out", "o2", "--strict", cwd=w)
    check("collect: the header-only replicas.csv shipped with the repository means 'no map'",
          r.returncode == 0 and table(w / "o2" / "ADEPT2_ensemble.csv")[0]["base_pid"] == "P1" and table(w / "o2" / "ADEPT2_ensemble.csv")[0]["n_expected"] == "")


# ------------------------------- the chain: run record -> calc_series -> calc_Kfluct -> collector
def test_chain(tmp):
    """Five replicas of one polymer in the folder layout of the pipeline. Replica 2 was built with
    the Dreiding fallback, the density record of replica 3 holds a NaN, the result files of replica
    4 exist twice, replica 5 never ran. The run records are written by the real Files/config.sh,
    the builder records by the real apg_meta.py."""
    sys.path.insert(0, str(ROOT / "1.AmorphousGeneration"))
    import apg_meta
    rng = rng_for(4)
    proj = tmp / "chain"
    proj.mkdir()
    (proj / "SMILES_base.csv").write_text("PID,SMILES\nP7,*CC*\n")
    r = run(AN / "make_replicas.py", "SMILES_base.csv", 5, cwd=proj)
    mp = {x["PID"]: x for x in table(proj / "replicas.csv")}
    check("chain: make_replicas writes the list and the map for 5 replicas", r.returncode == 0 and len(mp) == 5 and len(table(proj / "SMILES.csv")) == 5)
    data = proj / "POLYMER_DATA"
    n = 40000
    rho0 = {1: 1.000, 2: 1.100, 3: 1.004, 4: 1.008}
    for k in (1, 2, 3, 4):
        pid = f"P7R{k}"
        # run record, as a job start writes it (before anything is built)
        cmd = (f"set -u; initial_dir='{proj}'; source '{ROOT}/Files/config.sh'; export ADEPT_CODE_COMMIT=test123; "
               f"adept_load_config > /dev/null && adept_write_run_meta {pid}")
        rb = subprocess.run(["bash", "-c", cmd], env={"PATH": os.environ["PATH"]}, capture_output=True, text=True)
        if rb.returncode != 0:
            print(rb.stdout, rb.stderr)
        # builder record, as the builder writes it
        with contextlib.redirect_stdout(io.StringIO()):
            apg_meta.apply_seed({"ADEPT_SEED": mp[pid]["SEED"]})
        apg_meta._FF.clear()
        apg_meta._CHARGES.clear()
        apg_meta.note_forcefield("chain", "Dreiding" if k == 2 else "GAFF2")
        apg_meta.note_charges("chain", "rdkit_gasteiger")
        (data / "MODEL" / pid).mkdir(parents=True)
        apg_meta.write_builder_meta(pid, data / "MODEL" / pid)
        (data / "EMD" / pid).mkdir(parents=True)
        (data / "STRUCTURE" / pid).mkdir(parents=True)
        rec = data / "EMD" / pid / f"{pid}_npt_properties.dat"
        write_npt(rec, tv(rng, n), rho0=rho0[k])
        if k == 3:
            lines = rec.read_text().splitlines()
            p = lines[25001].split()
            p[4] = "nan"
            lines[25001] = " ".join(p)
            rec.write_text("\n".join(lines) + "\n")
        # replica 2 is analyzed by hand, without ADEPT_RUN_META: the labels are found on disk
        env = ENV if k == 2 else dict(ENV, ADEPT_RUN_META=str(data / "RESULTS" / f"run_meta.{pid}.json"))
        st_dir = data / "STRUCTURE" / pid
        rs = run(AN / "calc_series.py", pid, "DENSITY", "--file", f"../../EMD/{pid}/{pid}_npt_properties.dat", "--col", 5, "--units", "g/cm3",
                 "--tol", 0.005, cwd=st_dir, env=env, ok=(k != 3))
        rk = run(AN / "calc_Kfluct.py", pid, cwd=st_dir, env=env)
        if k == 3:
            check("chain: the NaN replica: calc_series says [FAIL] and exits 1; calc_Kfluct is not affected",
                  rs.returncode == 1 and rs.stdout.startswith("[FAIL]") and rk.returncode == 0)
        if k == 2:
            check("chain: analysis by hand (no ADEPT_RUN_META): no warning, labels found", "WARNING" not in rs.stderr + rk.stderr and rs.returncode == 0)
    recs = {(k, p): A.read_result(data / "STRUCTURE" / f"P7R{k}" / f"P7R{k}_{p}.result.json") for k in (1, 2, 3, 4) for p in ("DENSITY", "KFLUCT")}
    m1, m2 = recs[(1, "KFLUCT")]["meta"], recs[(2, "DENSITY")]["meta"]
    check("chain: result meta from the run record and the builder record (pipeline way)",
          (m1["base_pid"], m1["replica"], m1["seed"], m1["seed_applied"], m1["engine"], m1["force_field"], m1["force_field_used"], m1["charge_method"],
           m1["charge_method_applied"], m1["code_commit"], m1["meta_source"])
          == ("P7", "1", mp["P7R1"]["SEED"], mp["P7R1"]["SEED"], "lammps", "gaff2", "gaff2", "GASTEIGER", "rdkit_gasteiger", "test123", "env"), str(m1))
    check("chain: result meta found on disk for the run analyzed by hand; the Dreiding fallback is recorded",
          (m2["base_pid"], m2["replica"], m2["seed_applied"], m2["force_field"], m2["force_field_used"], m2["meta_source"])
          == ("P7", "2", mp["P7R2"]["SEED"], "gaff2", "dreiding", "found"), str(m2))
    kept = np.loadtxt(data / "EMD" / "P7R1" / "P7R1_npt_properties.dat")[int(0.1 * n):]
    check("chain: DENSITY of replica 1 is the mean of the kept rows of the EMD record; KFLUCT within 12% of the true K",
          abs(recs[(1, "DENSITY")]["value"] - kept[:, 4].mean()) < 1e-12 and abs(recs[(1, "KFLUCT")]["value"] / K0 - 1) < 0.12
          and recs[(1, "DENSITY")]["err_dof"] == 9 and recs[(1, "KFLUCT")]["err_dof"] == 4)
    check("chain: the invalid DENSITY result file says valid false; its KFLUCT file is valid", recs[(3, "DENSITY")]["valid"] is False and recs[(3, "KFLUCT")]["valid"] is True)
    # replica 4 exists twice (a second copy of the returned folder)
    shutil.copytree(data / "STRUCTURE" / "P7R4", proj / "second_copy" / "P7R4")

    r = run(AN / "collect_results.py", "POLYMER_DATA", "second_copy", "no_such_folder", "--out", "tables", cwd=proj)
    out = r.stdout
    check("chain: the collector finishes with exit status 0 and uses replicas.csv of the current folder", r.returncode == 0 and "replica map replicas.csv: 5 PIDs" in out, out[-300:] + r.stderr[-300:])
    if r.returncode != 0:
        return
    rows = {(x["pid"], x["property"]): x for x in table(proj / "tables" / "ADEPT2_results.csv")}
    ens = {(x["property"], x["force_field"]): x for x in table(proj / "tables" / "ADEPT2_ensemble.csv")}
    sk = table(proj / "tables" / "ADEPT2_skipped.csv")
    check("chain: 8 run rows (4 replicas x 2 properties), 4 ensemble rows, 2 skipped copies",
          len(rows) == 8 and set(ens) == {("DENSITY", "gaff2"), ("DENSITY", "dreiding"), ("KFLUCT", "gaff2"), ("KFLUCT", "dreiding")} and len(sk) == 2)

    def counts(e):
        return tuple(e[k] for k in ("n", "n_invalid", "n_expected", "n_missing", "n_elsewhere"))

    check("chain DENSITY, GAFF2 group: n 2, n_invalid 1, n_expected 5, n_missing 1, n_elsewhere 1", counts(ens[("DENSITY", "gaff2")]) == ("2", "1", "5", "1", "1"),
          str(counts(ens[("DENSITY", "gaff2")])))
    check("chain DENSITY, Dreiding group: n 1, n_invalid 0, n_expected 5, n_missing 1, n_elsewhere 3", counts(ens[("DENSITY", "dreiding")]) == ("1", "0", "5", "1", "3"))
    check("chain KFLUCT, GAFF2 group: n 3, n_invalid 0, n_expected 5, n_missing 1, n_elsewhere 1", counts(ens[("KFLUCT", "gaff2")]) == ("3", "0", "5", "1", "1"))
    check("chain KFLUCT, Dreiding group: n 1, n_invalid 0, n_expected 5, n_missing 1, n_elsewhere 3", counts(ens[("KFLUCT", "dreiding")]) == ("1", "0", "5", "1", "3"))
    for (prop, ks) in (("DENSITY", (1, 4)), ("KFLUCT", (1, 3, 4))):
        e = ens[(prop, "gaff2")]
        g = [recs[(k, prop)] for k in ks]
        want = A.ensemble_stats([x["value"] for x in g], [x["err_single"] for x in g], err_dof=[x["err_dof"] for x in g])
        check(f"chain {prop}, GAFF2 group: mean, std, chi2_red, chi2_p from the valid runs with their err_dof ({g[0]['err_dof']})",
              all(abs(float(e[k]) - want[k]) < 1e-7 * abs(want[k]) for k in ("mean", "std", "sem", "ci95", "chi2_red", "chi2_p", "err_single_rms", "scatter_ratio"))
              and f"{g[0]['err_dof']} degrees of freedom" in e["chi2_p_method"], f"mean {e['mean']}, p {e['chi2_p']}")
        check(f"chain {prop}, GAFF2 group: n_converged and n_err_reliable recounted from the result files",
              e["n_converged"] == str(sum(x["converged"] == "converged" for x in g))
              and e["n_err_reliable"] == str(sum(x["err_reliable"] is True and x["converged"] != "drifting" for x in g)),
              f"converged {e['n_converged']}, reliable {e['n_err_reliable']} of {len(g)}")
    check("chain: ensemble flags", ens[("DENSITY", "gaff2")]["flags"] == "invalid; duplicates; split; missing" and ens[("DENSITY", "dreiding")]["flags"] == "split; missing"
          and ens[("KFLUCT", "gaff2")]["flags"] == "duplicates; split; missing" and ens[("KFLUCT", "dreiding")]["flags"] == "split; missing",
          str([e["flags"] for e in ens.values()]))
    check("chain: ensemble labels", all((e["base_pid"], e["engine"], e["charge_method"], e["charge_method_applied"], e["labeled"])
                                        == ("P7", "lammps", "GASTEIGER", "rdkit_gasteiger", "yes") for e in ens.values())
          and ens[("DENSITY", "gaff2")]["units"] == "g/cm3" and ens[("KFLUCT", "gaff2")]["units"] == "GPa")
    r3, r4, r2 = rows[("P7R3", "DENSITY")], rows[("P7R4", "KFLUCT")], rows[("P7R2", "DENSITY")]
    check("chain: run rows: invalid run listed with valid = no and a blank value; duplicate flagged; fallback force field; seeds confirmed",
          r3["valid"] == "no" and r3["value"] == "" and r4["duplicate"] == "2 identical copies, counted once" and "second_copy" not in r4["file"]
          and (r2["force_field"], r2["force_field_requested"], r2["meta_source"]) == ("dreiding", "gaff2", "found")
          and all(x["seed"] == mp[x["pid"]]["SEED"] == x["seed_applied"] and x["seed_check"] == "ok" and x["base_pid"] == "P7"
                  and x["replica"] == x["pid"][-1] and x["charge_method_applied"] == "rdkit_gasteiger" and x["record_ps"] == "3600" for x in rows.values())
          and all(x["err_dof"] == ("9" if p == "DENSITY" else "4") for (_, p), x in rows.items() if x["valid"] == "yes"))
    warns = [line for line in out.splitlines() if line.startswith("[WARN]")]
    want_parts = ["ROOT no_such_folder does not exist",
                  "2 run(s) were found in more than one file with the same content",
                  "P7R3 DENSITY: the result holds no finite value",
                  "P7 DENSITY: the runs fall into 2 groups that are not averaged together (force_field dreiding: 1 run(s); force_field gaff2: 3 run(s))",
                  "P7 KFLUCT: the runs fall into 2 groups that are not averaged together (force_field dreiding: 1 run(s); force_field gaff2: 3 run(s))",
                  "P7 DENSITY: 1 of the 5 replicas in the map have no result file: P7R5 (replica 5)",
                  "P7 KFLUCT: 1 of the 5 replicas in the map have no result file: P7R5 (replica 5)"]
    check("chain: exactly the seven expected warnings (missing root, duplicate, invalid, split x 2, missing replica x 2)",
          len(warns) == 7 and all(any(p in w for w in warns) for p in want_parts), "\n".join(warns) if len(warns) != 7 else "")
    check("chain: the skipped section lists the two copies", "Skipped files (2)" in out and all("second_copy" in x["file"] and "identical copy" in x["reason"] for x in sk))
    r = run(AN / "collect_results.py", "POLYMER_DATA", "second_copy", "--out", "tables_strict", "--strict", cwd=proj, ok=False)
    check("chain: --strict gives exit status 2 and still writes the tables", r.returncode == 2 and (proj / "tables_strict" / "ADEPT2_ensemble.csv").exists())
    # a second, different result for replica 1 (an older analysis left in another folder)
    old = proj / "second_copy" / "P7R1"
    old.mkdir()
    j = json.loads((data / "STRUCTURE" / "P7R1" / "P7R1_DENSITY.result.json").read_text())
    j["value"] += 0.05
    (old / "P7R1_DENSITY.result.json").write_text(json.dumps(j))
    os.utime(old / "P7R1_DENSITY.result.json", (1_600_000_000, 1_600_000_000))
    r = run(AN / "collect_results.py", "POLYMER_DATA", "second_copy", "--out", "tables2", cwd=proj, ok=False)
    check("chain: two different results for one run stop the collector: [ERROR], exit status 1, no table",
          r.returncode == 1 and "[ERROR] P7R1 DENSITY" in r.stdout and not (proj / "tables2").exists() and clean(r.stderr))
    r = run(AN / "collect_results.py", "POLYMER_DATA", "second_copy", "--out", "tables2", "--allow-duplicates", cwd=proj)
    e = {(x["property"], x["force_field"]): x for x in table(proj / "tables2" / "ADEPT2_ensemble.csv")}[("DENSITY", "gaff2")] if r.returncode == 0 else {}
    check("chain: with --allow-duplicates the newest file is used and the mean is the one of the current files",
          r.returncode == 0 and e.get("mean") == ens[("DENSITY", "gaff2")]["mean"] and e.get("n") == "2")


def group(fn, *args):
    """Run one group of checks. A group that stops with an exception counts as a failure and the
    groups that do not need its result still run."""
    if any(x is None for x in args):
        FAILS.append(f"{fn.__name__}: not run")
        print(f"FAIL  {fn.__name__}: not run, an earlier group it needs stopped")
        return None
    try:
        out = fn(*args)
        return True if out is None else out
    except Exception as exc:                      # noqa: BLE001 - any error is a failed group
        import traceback
        traceback.print_exc(file=sys.stdout)
        FAILS.append(f"{fn.__name__}: stopped with {exc.__class__.__name__}")
        print(f"FAIL  {fn.__name__}: stopped with {exc.__class__.__name__}: {exc}")
        return None


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp).resolve()
        mp = group(test_replicas, tmp)
        series = group(test_series, tmp, mp)
        group(test_kfluct_cli, tmp)
        group(test_kfluct_statistics)
        group(test_builder, tmp, mp)
        group(test_collect_series, tmp, mp, series)
        group(test_collect_rules, tmp)
        group(test_chain, tmp)
    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
