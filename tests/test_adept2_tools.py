#!/usr/bin/env python3
"""End-to-end tests of calc_series.py, make_replicas.py and collect_results.py on files with
known answers. Run:  python tests/test_adept2_tools.py     (a few seconds)"""
import csv
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
AN = ROOT / "3.Analysis"
sys.path.insert(0, str(AN))
import adept_stats as A  # noqa: E402

FAILS = []


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}")


def run(*args, cwd=None, env=None, ok=True):
    r = subprocess.run([sys.executable, *map(str, args)], cwd=cwd, env=env, capture_output=True, text=True)
    if ok and r.returncode != 0:
        print(r.stdout, r.stderr)
    return r


def main():
    rng = np.random.default_rng(7)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        # --- make_replicas
        (tmp / "S.csv").write_text("PID,SMILES\nP1,*CC*\nP2,*CC(*)C\n")
        r = run(AN / "make_replicas.py", tmp / "S.csv", 3, "--out", tmp / "Sr.csv", "--map", tmp / "map.csv")
        rows = list(csv.DictReader(open(tmp / "Sr.csv")))
        mp = list(csv.DictReader(open(tmp / "map.csv")))
        check("replicas: 2 polymers x 3 -> 6 rows", r.returncode == 0 and len(rows) == 6 and len(mp) == 6)
        check("replicas: names and SMILES", [x["PID"] for x in rows] == ["P1R1", "P1R2", "P1R3", "P2R1", "P2R2", "P2R3"]
              and rows[3]["SMILES"] == "*CC(*)C")
        check("replicas: map base and number", (mp[4]["BASE_PID"], mp[4]["REPLICA"]) == ("P2", "2"))
        seeds = [int(x["SEED"]) for x in mp]
        check("replicas: seeds distinct, in 1..2^31-1", len(set(seeds)) == 6 and all(1 <= s <= 2147483647 for s in seeds))
        run(AN / "make_replicas.py", tmp / "S.csv", 3, "--out", tmp / "Sr2.csv", "--map", tmp / "map2.csv")
        check("replicas: regenerating gives the same seeds", (tmp / "map.csv").read_text() == (tmp / "map2.csv").read_text())
        (tmp / "dup.csv").write_text("PID,SMILES\nP1,*CC*\nP1,*CC*\n")
        check("replicas: duplicate PID rejected", run(AN / "make_replicas.py", tmp / "dup.csv", 2, "--out", tmp / "x.csv",
                                                      "--map", tmp / "y.csv", ok=False).returncode != 0)

        # --- calc_series on six runs whose true means are known
        # density-like column 5: run k has true mean mu_k; noise AR(1) phi 0.9 with sd 0.004
        phi, sd, n = 0.9, 0.004, 40000
        true = {"P1": 1.000, "P2": 1.200}
        offs = {"P1": [0.000, 0.000, 0.000], "P2": [-0.010, 0.000, 0.010]}   # P2: real sample-to-sample scatter
        sem_true = sd * math.sqrt((1 + phi) / (1 - phi) / (0.9 * n))
        vals = {}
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
                import os
                env = dict(os.environ, ADEPT_RUN_META=str(meta))
                r = run(AN / "calc_series.py", pid, "DENSITY", "--file", "rec.dat", "--col", 5, "--units", "g/cm3", cwd=d, env=env)
                res = A.read_result(d / f"{pid}_DENSITY.result.json")
                vals[pid] = res
                direct = col5[int(0.1 * n):].mean()
                check(f"series {pid}: value equals the direct mean", abs(res["value"] - direct) < 1e-12)
        errs = np.array([v["err_single"] for v in vals.values()])
        check("series: error bars scatter around the exact standard error (9 dof: each within 0.4-1.7, mean within 0.75-1.25)",
              np.all((errs / sem_true > 0.4) & (errs / sem_true < 1.7)) and 0.75 < (errs / sem_true).mean() < 1.25,
              f"ratios {np.round(errs / sem_true, 2)}")
        z = [(vals[f'{b}R{k}']['value'] - true[b] - offs[b][k - 1]) / vals[f'{b}R{k}']['err_single'] for b in true for k in (1, 2, 3)]
        check("series: all six values within 4 error bars of the truth", max(abs(v) for v in z) < 4, f"z {np.round(z, 2)}")
        check("series: stationary records marked converged", all(v["converged"] == "converged" for v in vals.values()))
        check("series: meta copied from ADEPT_RUN_META", vals["P1R1"]["meta"]["charge_method"] == "RESP")
        check("series: details hold the autocorrelation time", vals["P1R1"]["details"]["n_eff_acf"] > 1000 and 0.5 < vals["P1R1"]["details"]["tau_acf_ps"] < 2.0,
              f"tau {vals['P1R1']['details']['tau_acf_ps']:.2f} ps (exact 0.95)")
        check("series: column out of range rejected", run(AN / "calc_series.py", "P1R1", "X", "--file", "rec.dat", "--col", 9,
                                                         "--units", "u", cwd=tmp / "runs" / "P1R1", ok=False).returncode != 0)

        # --- collect_results
        r = run(AN / "collect_results.py", tmp / "runs", "--replicas", tmp / "map.csv", "--out", tmp / "out")
        runs = list(csv.DictReader(open(tmp / "out" / "ADEPT2_results.csv")))
        ens = {x["base_pid"]: x for x in csv.DictReader(open(tmp / "out" / "ADEPT2_ensemble.csv"))}
        check("collect: 6 run rows, 2 ensemble rows", r.returncode == 0 and len(runs) == 6 and len(ens) == 2)
        check("collect: replica and seed from the map", runs[0]["base_pid"] == "P1" and runs[0]["replica"] == "1" and runs[0]["seed"] == mp[0]["SEED"])
        for b in true:
            v = np.array([vals[f"{b}R{k}"]["value"] for k in (1, 2, 3)])
            e = ens[b]
            ok = (abs(float(e["mean"]) - v.mean()) < 1e-7 and abs(float(e["std"]) - v.std(ddof=1)) < 1e-7
                  and abs(float(e["sem"]) - v.std(ddof=1) / math.sqrt(3)) < 1e-7
                  and abs(float(e["ci95"]) - 4.302653 * v.std(ddof=1) / math.sqrt(3)) < 1e-6 and e["n"] == "3")
            check(f"collect {b}: mean, std, sem, ci95 match a direct calculation", ok)
        check("collect P1: scatter explained by single-run errors", float(ens["P1"]["chi2_p"]) > 0.05, f"p {ens['P1']['chi2_p']}, ratio {ens['P1']['scatter_ratio']}")
        check("collect P2: scatter not explained (true sample differences)", float(ens["P2"]["chi2_p"]) < 0.001 and float(ens["P2"]["scatter_ratio"]) > 10,
              f"p {ens['P2']['chi2_p']}, ratio {ens['P2']['scatter_ratio']}")
        check("collect: n_converged counted", ens["P1"]["n_converged"] == "3")
        # without the map, each PID is its own ensemble of one
        run(AN / "collect_results.py", tmp / "runs", "--out", tmp / "out2")
        e2 = list(csv.DictReader(open(tmp / "out2" / "ADEPT2_ensemble.csv")))
        check("collect: no map -> 6 ensembles of one, blank errors", len(e2) == 6 and all(x["n"] == "1" and x["sem"] == "" for x in e2))
        # a root given twice must not double the rows
        run(AN / "collect_results.py", tmp / "runs", tmp / "runs", "--replicas", tmp / "map.csv", "--out", tmp / "out3")
        check("collect: a folder given twice is counted once", len(list(csv.DictReader(open(tmp / "out3" / "ADEPT2_results.csv")))) == 6)
        check("collect: empty folder is an error", run(AN / "collect_results.py", tmp / "out2" / "none", ok=False).returncode != 0)

    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
