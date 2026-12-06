#!/usr/bin/env python3
"""Known-answer tests for 3.Analysis/adept_stats.py.

Run:  python tests/test_adept_stats.py        (numpy and scipy only; about a minute)

The test series is the AR(1) process x[t] = phi x[t-1] + e[t], e ~ N(0,1), for which everything is
known exactly: mean 0, variance 1/(1-phi^2), rho(k) = phi^k, statistical inefficiency
g = (1+phi)/(1-phi), and standard error of the mean sqrt(var * g / N) for long records.
Each check prints the measured number, the expected number and the accepted range.
Exit code 0 when every check passes.
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "3.Analysis"))
import adept_stats as A  # noqa: E402

RNG = np.random.default_rng(20261128)
FAILS = []


def ar1(n, phi, size=None):
    """Stationary AR(1) series; shape (size, n) or (n,)."""
    shape = (n,) if size is None else (size, n)
    e = RNG.standard_normal(shape)
    x0 = RNG.standard_normal(shape[:-1]) / math.sqrt(1.0 - phi * phi)
    e[..., 0] = x0                      # start in the stationary distribution
    x = lfilter([1.0], [1.0, -phi], e, axis=-1)
    return x


def check(name, got, lo, hi, expect=""):
    ok = lo <= got <= hi
    if not ok:
        FAILS.append(name)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<62s} got {got:10.4g}   expected {expect or '-':<10s} range [{lo:.4g}, {hi:.4g}]")


def test_acf_and_g():
    x = ar1(400000, 0.9)
    rho = A.acf(x)
    check("acf rho(1), phi=0.9", rho[1], 0.895, 0.905, "0.9")
    check("acf rho(10), phi=0.9", rho[10], 0.33, 0.37, "0.3487")
    for phi, n in ((0.0, 200000), (0.5, 200000), (0.9, 400000), (0.99, 2000000)):
        g_true = (1 + phi) / (1 - phi)
        g, _, hit = A.statistical_inefficiency(ar1(n, phi))
        check(f"statistical inefficiency g, phi={phi}", g / g_true, 0.90, 1.10, "1 (ratio)")
        check(f"  window found inside record, phi={phi}", float(not hit), 1, 1, "1")


def two_scale(n, phi2, var2, size):
    """Fast AR(1) (phi 0.9, variance 5.26) plus a slow AR(1) of variance var2/(1-phi2^2)... scaled:
    returns the series and the exact standard error of its mean for long records."""
    fast = ar1(n, 0.9, size)
    slow = ar1(n, phi2, size) * math.sqrt(1 - phi2 * phi2) * math.sqrt(var2)     # variance var2
    v1, g1, g2 = 1.0 / (1 - 0.81), 19.0, (1 + phi2) / (1 - phi2)
    return fast + slow, math.sqrt((v1 * g1 + var2 * g2) / n)


def test_series_error_coverage():
    # one time scale, long records: the error must match the true scatter of the mean.
    # +-1 err of a 9-degree-of-freedom standard error covers 65.7%; +-2.262 err covers 95%.
    for phi, n, reps in ((0.0, 5000, 600), (0.9, 20000, 600), (0.98, 50000, 400)):
        xs = ar1(n, phi, reps)
        res = [A.series_stats(x) for x in xs]
        means = np.array([r["value"] for r in res])
        errs = np.array([r["err"] for r in res])
        true_sem = math.sqrt(1.0 / (1 - phi * phi) * (1 + phi) / (1 - phi) / n)
        check(f"series err / true sem, phi={phi}, N={n}", errs.mean() / true_sem, 0.93, 1.03, "0.97")
        check(f"  scatter of means / true sem, phi={phi}", means.std(ddof=1) / true_sem, 0.90, 1.10, "1")
        check(f"  coverage of +-1 err, phi={phi}", float((np.abs(means) < errs).mean()), 0.60, 0.72, "0.657")
        check(f"  coverage of +-2.262 err, phi={phi}", float((np.abs(means) < 2.262 * errs).mean()), 0.92, 0.975, "0.95")
        check(f"  marked reliable, phi={phi}", float(np.mean([r["err_reliable"] for r in res])), 0.88, 1.0, "0.93")
        aerr = np.array([r["err_acf"] for r in res])
        check(f"  autocorrelation err / true sem, phi={phi}", aerr.mean() / true_sem, 0.93, 1.05, "1")
        berr = np.array([r["err_blocking"] for r in res])
        check(f"  blocking err / true sem, phi={phi}", berr.mean() / true_sem, 0.85, 1.10, "1")
    # two time scales (fast fluctuations plus a weak slow mode), slow mode well inside the record
    for phi2, var2, n, reps, lo in ((0.9995, 0.05, 400000, 200, 0.88), (0.999, 0.2, 100000, 300, 0.84)):
        xs, true_sem = two_scale(n, phi2, var2, reps)
        res = [A.series_stats(x) for x in xs]
        means = np.array([r["value"] for r in res])
        errs = np.array([r["err"] for r in res])
        tag = f"slow phi={phi2}, {n * (1 - phi2) / (1 + phi2):.0f} slow times"
        check(f"two scales: err / true sem, {tag}", errs.mean() / true_sem, lo, 1.03, "0.9-0.95")
        check(f"  coverage of +-2.262 err, {tag}", float((np.abs(means) < 2.262 * errs).mean()), 0.88, 0.975, "0.95")
        aerr = np.array([r["err_acf"] for r in res])
        check(f"  autocorrelation err / true sem (too small), {tag}", aerr.mean() / true_sem, 0.2, 0.6, "0.3-0.5")
    # slow mode not resolved by the record. The error is too small. The flag catches it when the
    # slow mode is strong enough to dominate the block means, and mostly misses a weak one: one run
    # cannot show a weak mode slower than its blocks. This is a limit of any single-run error bar.
    for phi2, var2, n, reps, flo, fhi, what in ((0.9998, 0.5, 72000, 300, 0.90, 1.0, "strong"),
                                                (0.99995, 0.5, 72000, 300, 0.90, 1.0, "strong"),
                                                (0.9998, 0.02, 72000, 300, 0.10, 0.50, "weak"),
                                                (0.99995, 0.02, 72000, 300, 0.10, 0.50, "weak")):
        xs, true_sem = two_scale(n, phi2, var2, reps)
        res = [A.series_stats(x) for x in xs]
        means = np.array([r["value"] for r in res])
        errs = np.array([r["err"] for r in res])
        tag = f"{what} slow mode, {n * (1 - phi2) / (1 + phi2):.0f} slow times"
        check(f"unresolved: err / actual scatter (<1), {tag}", errs.mean() / means.std(ddof=1), 0.1, 0.90, "<1")
        check(f"  fraction marked unreliable, {tag}", 1 - float(np.mean([r["err_reliable"] for r in res])), flo, fhi,
              ">0.9" if what == "strong" else "0.1-0.5")
    # short record (about 10 independent samples)
    phi, n, reps = 0.95, 400, 600
    res = [A.series_stats(x) for x in ar1(n, phi, reps)]
    means = np.array([r["value"] for r in res])
    errs = np.array([r["err"] for r in res])
    check("short record: err / actual scatter (expected < 1)", errs.mean() / means.std(ddof=1), 0.3, 1.0, "<1")
    check("short record: fraction marked reliable", float(np.mean([r["err_reliable"] for r in res])), 0.0, 0.02, "0")


def test_function_stats():
    # variance of AR(1): true value 1/(1-phi^2); a fluctuation-formula type of quantity
    phi, n, reps = 0.9, 40000, 500
    true = 1.0 / (1 - phi * phi)
    res = [A.function_stats(x, np.var, n_blocks=10) for x in ar1(n, phi, reps)]
    vals = np.array([r["value"] for r in res])
    errs = np.array([r["err"] for r in res])
    check("jackknife: mean of variance / true", vals.mean() / true, 0.99, 1.01, "1")
    check("jackknife: err / actual scatter", errs.mean() / vals.std(ddof=1), 0.88, 1.12, "1")
    check("jackknife: coverage of +-1 err", float((np.abs(vals - true) < errs).mean()), 0.58, 0.74, "0.66 (t, 9 dof)")
    # for a plain mean the jackknife equals the block standard error exactly
    x = ar1(20000, 0.5)
    r = A.function_stats(x, np.mean, n_blocks=10)
    bm = np.array([b.mean() for b in np.array_split(x, 10)])
    check("jackknife of a mean / block standard error", r["err"] / (bm.std(ddof=1) / math.sqrt(10)), 0.9999, 1.0001, "1")

    # reliability flag for a derived quantity (the variance), same three situations as for a mean
    rel = float(np.mean([r["err_reliable"] for r in res]))
    check("derived flag: stationary record marked reliable", rel, 0.86, 1.0, "about 0.92 (two tests, each with a few % false alarms)")

    def modulated(n, size, slow_phi, amp):
        """White noise whose standard deviation is exp(amp * s(t)), s a unit-variance AR(1) with
        coefficient slow_phi: the variance itself has a slow mode."""
        s_ = ar1(n, slow_phi, size) * math.sqrt(1 - slow_phi * slow_phi)
        return RNG.standard_normal((size, n)) * np.exp(amp * s_)

    n, reps = 40000, 300
    # slow mode in the variance with correlation time 2 blocks of the 40 used by the flag (2000 samples)
    res = [A.function_stats(x, np.var) for x in modulated(n, reps, math.exp(-1 / 2000.0), 0.3)]
    vals = np.array([r["value"] for r in res]); errs = np.array([r["err"] for r in res])
    check("derived flag: slow variance mode, err / actual scatter (error still fair)", errs.mean() / vals.std(ddof=1), 0.6, 1.15, "somewhat below 1")
    check("derived flag: slow variance mode marked unreliable", 1 - float(np.mean([r["err_reliable"] for r in res])), 0.9, 1.0, "close to 1")
    # mode slower than the whole record: the error bar is far too small
    res = [A.function_stats(x, np.var) for x in modulated(n, reps, math.exp(-1 / 80000.0), 0.3)]
    vals = np.array([r["value"] for r in res]); errs = np.array([r["err"] for r in res])
    check("derived flag: unresolved slow mode, err / actual scatter (error too small)", errs.mean() / vals.std(ddof=1), 0.0, 0.6, "well below 1")
    check("derived flag: unresolved slow mode marked unreliable", 1 - float(np.mean([r["err_reliable"] for r in res])), 0.9, 1.0, "close to 1")
    # weak slow mode: the known blind spot, reported not hidden
    res = [A.function_stats(x, np.var) for x in modulated(n, reps, math.exp(-1 / 80000.0), 0.03)]
    vals = np.array([r["value"] for r in res]); errs = np.array([r["err"] for r in res])
    print(f"  [info] weak unresolved slow mode: err / actual scatter {errs.mean() / vals.std(ddof=1):.2f}, "
          f"fraction marked unreliable {1 - float(np.mean([r['err_reliable'] for r in res])):.2f}")
    r = A.function_stats(ar1(100, 0.5), np.var)
    check("derived flag: record shorter than 160 samples marked unreliable", float(r["err_reliable"]), 0, 0, "0")


def test_trend():
    phi, n, reps = 0.9, 40000, 500
    sd = math.sqrt(1.0 / (1 - phi * phi))
    base = 100.0
    # stationary: false alarms at most about alpha
    st = [A.series_convergence(base + x, tol=0.0) for x in ar1(n, phi, reps)]
    check("trend: false 'drifting' rate on stationary data (tol=0)", float(np.mean([s["status"] == "drifting" for s in st])), 0.0, 0.09, "0.05")
    # stationary and precise: converged
    st = [A.series_convergence(base + x, tol=0.01) for x in ar1(n, phi, 200)]
    check("trend: stationary, tol 1% -> 'converged' rate", float(np.mean([s["status"] == "converged" for s in st])), 0.98, 1.0, "1")
    # relaxing: mean falls by 5% of base over the record (exponential, time constant N/3)
    t = np.arange(n)
    relax = 5.0 * np.exp(-t / (n / 3.0))
    st = [A.series_convergence(base + relax + x, tol=0.01) for x in ar1(n, phi, 200)]
    check("trend: 5% relaxation -> 'drifting' rate", float(np.mean([s["status"] == "drifting" for s in st])), 0.98, 1.0, "1")
    d = np.array([s["drift"] for s in st])
    blocks = np.array([b.mean() for b in np.array_split(relax, 10)])
    exp_drift = np.polyfit(np.arange(10), blocks, 1)[0] * 9
    check("trend: fitted drift / exact drift of the relaxation", d.mean() / exp_drift, 0.97, 1.03, "1")
    # noisy: scatter far above the tolerance and no drift -> undetermined
    st = [A.series_convergence(base + 300 * x / sd, tol=0.001) for x in ar1(2000, phi, 200)]
    check("trend: noisy record, tol 0.1% -> 'undetermined' rate", float(np.mean([s["status"] == "undetermined" for s in st])), 0.90, 1.0, "~0.95")
    # the convergence curve ends at the full-record value
    x = base + ar1(n, phi)
    c = A.series_convergence(x)["curve"]
    check("curve: last point equals the full mean (difference)", abs(c[-1][1] - x.mean()), 0.0, 1e-12, "0")
    check("curve: number of points", len(c), 10, 10, "10")


def test_equilibration():
    phi, n, reps = 0.9, 40000, 100
    t = np.arange(n)
    tau = 2000.0
    t0s, bias_cut, bias_raw = [], [], []
    for x in ar1(n, phi, reps):
        y = x + 25.0 * np.exp(-t / tau)          # transient of about 11 standard deviations
        t0, g, neff = A.detect_equilibration(y)
        r = A.series_stats(y[t0:])
        t0s.append(t0)
        bias_cut.append(r["value"] / r["err"])
        bias_raw.append(y.mean())
    check("equilibration: median start / transient time constant", float(np.median(t0s)) / tau, 2.0, 8.0, "a few")
    check("equilibration: |mean after cut| / err, median", float(np.median(np.abs(bias_cut))), 0.0, 1.6, "0.67 unbiased")
    check("equilibration: mean without the cut (bias present)", float(np.mean(bias_raw)), 1.0, 1.5, "1.25")
    t0 = [A.detect_equilibration(x)[0] for x in ar1(n, phi, 60)]
    check("equilibration: stationary data, median start / N", float(np.median(t0)) / n, 0.0, 0.1, "0")


def test_ensemble():
    v = [1.0, 2.0, 3.0, 4.0, 6.0]
    e = A.ensemble_stats(v)
    check("ensemble: mean", e["mean"], 3.2 - 1e-12, 3.2 + 1e-12, "3.2")
    check("ensemble: std", e["std"], 1.923538 - 1e-5, 1.923538 + 1e-5, "1.923538")
    check("ensemble: sem", e["sem"], 0.860233 - 1e-5, 0.860233 + 1e-5, "0.860233")
    check("ensemble: ci95 (t=2.776445)", e["ci95"], 2.388389 - 1e-4, 2.388389 + 1e-4, "2.388389")
    # coverage of the 95% interval for n = 5 normal samples
    d = RNG.normal(10.0, 2.0, size=(20000, 5))
    cov = np.mean([abs(A.ensemble_stats(r)["mean"] - 10.0) < A.ensemble_stats(r)["ci95"] for r in d[:4000]])
    check("ensemble: coverage of ci95, n=5", float(cov), 0.94, 0.96, "0.95")
    # chi-square: single-run errors equal to the true scatter -> explained in about 95% of cases
    ok = np.mean([A.ensemble_stats(r, [2.0] * 5)["scatter_explained_by_single_run_error"] for r in d[:4000]])
    check("ensemble: scatter explained when errors are right", float(ok), 0.93, 0.97, "0.95")
    # single-run errors three times too small: exact rate is P(chi2_4 < 9.488/9) = 0.0986, so with
    # five runs the test misses a threefold underestimate one time in ten
    ok = np.mean([A.ensemble_stats(r, [2.0 / 3] * 5)["scatter_explained_by_single_run_error"] for r in d[:4000]])
    check("ensemble: scatter explained when errors are 3x too small", float(ok), 0.08, 0.12, "0.0986")
    ok = np.mean([A.ensemble_stats(r, [0.2] * 5)["scatter_explained_by_single_run_error"] for r in d[:4000]])
    check("ensemble: scatter explained when errors are 10x too small", float(ok), 0.0, 0.003, "0.0001")
    rr = np.mean([A.ensemble_stats(r, [2.0] * 5)["scatter_ratio"] for r in d[:4000]])
    check("ensemble: scatter ratio when errors are right", float(rr), 0.90, 1.0, "0.94 (c4)")
    check("ensemble: n=1 gives no error (nan)", float(math.isnan(A.ensemble_stats([1.0])["sem"])), 1, 1, "1")


def test_result_file():
    with tempfile.TemporaryDirectory() as d:
        x = 1.2 + 0.01 * ar1(20000, 0.8)
        s = A.series_stats(x, dt=0.1)
        conv = A.series_convergence(x)
        p = A.write_result("PIDTEST", "DENSITY", s["value"], "g/cm3", err=s["err"], err_method=s["err_method"],
                           err_reliable=s["err_reliable"], convergence=conv, method="time average",
                           details={"nan_field": float("nan"), "np_int": np.int64(3)}, meta={"engine": "lammps"}, directory=d)
        r = A.read_result(p)
        check("result file: value round trip (difference)", abs(r["value"] - s["value"]), 0.0, 1e-15, "0")
        check("result file: err round trip (difference)", abs(r["err_single"] - s["err"]), 0.0, 1e-15, "0")
        check("result file: NaN stored as null", float(r["details"]["nan_field"] is None), 1, 1, "1")
        check("result file: status copied to 'converged'", float(r["converged"] == conv["status"]), 1, 1, "1")
        check("result file: name", float(p.name == "PIDTEST_DENSITY.result.json"), 1, 1, "1")
        (Path(d) / "bad.json").write_text('{"schema": "other"}')
        try:
            A.read_result(Path(d) / "bad.json")
            bad = 0.0
        except ValueError:
            bad = 1.0
        check("result file: wrong schema rejected", bad, 1, 1, "1")


if __name__ == "__main__":
    for fn in (test_acf_and_g, test_series_error_coverage, test_function_stats, test_trend,
               test_equilibration, test_ensemble, test_result_file):
        print(f"\n== {fn.__name__}")
        fn()
    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
