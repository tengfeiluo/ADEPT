#!/usr/bin/env python3
"""Known-answer tests for 3.Analysis/adept_stats.py.

Run:  python tests/test_adept_stats.py        (numpy and scipy only; about a minute)

The test series is the AR(1) process x[t] = phi x[t-1] + e[t], e ~ N(0,1), for which everything is
known exactly: mean 0, variance 1/(1-phi^2), rho(k) = phi^k, statistical inefficiency
g = (1+phi)/(1-phi), and standard error of the mean sqrt(var * g / N) for long records.
Each check prints the measured number, the expected number and the accepted range.
Exit code 0 when every check passes.

Three kinds of checks:
  pins          exact identities and hand-computed numbers (no random numbers, or a range of
                rounding size). They hold a formula in place: block count, degrees of freedom,
                critical values, every rule of the reliability flag and of the status.
  statistical   a rate or a ratio over many random series. The accepted range is meant to lie
                about four standard deviations of the check's own sampling noise away from the
                expected value (rate_band() below gives that range for a rate). Measured: 20 of
                20 seed values pass; from the spread of every check over those runs the chance
                that a correct implementation fails the file is about 1% per run (4% by a
                cautious estimate). A failure that goes away with another seed value and shows
                a number just outside its range is such a case.
  [info]        printed, not checked: known limits, and numbers that test only the generator.

Random numbers: every seed is offset by the environment variable ADEPT_TEST_SEED (default 0, the
shipped seeds). Run with other values to see that no check depends on the seed:
    for s in $(seq 1 20); do ADEPT_TEST_SEED=$s python3 tests/test_adept_stats.py | tail -1; done
"""
import contextlib
import io
import json
import math
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy import stats as st
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "3.Analysis"))
import adept_stats as A  # noqa: E402

SEED = int(os.environ.get("ADEPT_TEST_SEED", "0"))
RNG = np.random.default_rng(20261128 + SEED)
FAILS = []
T8 = 2.3060041350333704          # Student t, 97.5%, 8 degrees of freedom (10 blocks, straight line)
INFLATION = getattr(A, "_trend_inflation", lambda phi, n, k=1: float("nan"))


def rng_for(k):
    """A separate generator for one group of checks, so that adding a check to one group does not
    change the random numbers of the others."""
    return np.random.default_rng(20261206 + 1000 * k + SEED)


def ar1(n, phi, size=None, rng=None):
    """Stationary AR(1) series; shape (size, n) or (n,)."""
    rng = RNG if rng is None else rng
    shape = (n,) if size is None else (size, n)
    e = rng.standard_normal(shape)
    x0 = rng.standard_normal(shape[:-1]) / math.sqrt(1.0 - phi * phi)
    e[..., 0] = x0                      # start in the stationary distribution
    x = lfilter([1.0], [1.0, -phi], e, axis=-1)
    return x


def ar1_tau(rng, size, n, tau):
    """Stationary AR(1) with correlation time tau samples and unit standard deviation; shape (size, n)."""
    phi = math.exp(-1.0 / tau)
    return ar1(n, phi, size, rng) * math.sqrt(1.0 - phi * phi)


def check(name, got, lo, hi, expect=""):
    ok = lo <= got <= hi
    if not ok:
        FAILS.append(name)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<62s} got {got:10.4g}   expected {expect or '-':<10s} range [{lo:.4g}, {hi:.4g}]")


def check_true(name, cond, expect="1"):
    check(name, float(bool(cond)), 1, 1, expect)


def check_ratio(name, got, want, rel=1e-9):
    """got / want equal to 1 within rounding (want computed independently in the test)."""
    check(name, got / want if want != 0 else float("inf"), 1 - rel, 1 + rel, "1 (ratio)")


def rate_band(p, n, z=4.0):
    """Accepted range for a rate measured on n independent cases when the true rate is p:
    p +- z binomial standard deviations (z = 4: a correct code falls outside 1 time in 16,000)."""
    half = z * math.sqrt(p * (1.0 - p) / n)
    return max(0.0, p - half), min(1.0, p + half)


def raises(exc, fn, *a, **k):
    """1.0 when fn raises exactly a ValueError-type error exc (and its message is one line)."""
    try:
        fn(*a, **k)
    except exc as e:
        return 1.0 if "\n" not in str(e) else 0.0
    except Exception:
        return 0.0
    return 0.0


def square(n, half, amp=1.0):
    """Square wave: +amp for `half` samples, -amp for the next `half`, and so on."""
    return np.where((np.arange(n) // half) % 2 == 0, amp, -amp)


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
        check(f"series err / true sem, phi={phi}, N={n}", errs.mean() / true_sem, 0.915, 1.03, "0.97")
        # the generator alone (no error-bar code): printed, not counted as a check
        print(f"  [info] generator: scatter of the means / true sem, phi={phi}: {means.std(ddof=1) / true_sem:.3f}")
        # rms error against the scatter actually seen: both are estimates (the ratio scatters by 3 to 5%)
        check(f"  rms err / actual scatter of the means, phi={phi}", math.sqrt((errs ** 2).mean()) / means.std(ddof=1), 0.78, 1.24, "1")
        lo, hi = rate_band(0.657, reps)
        check(f"  coverage of +-1 err, phi={phi}", float((np.abs(means) < errs).mean()), lo, hi, "0.657")
        lo, hi = rate_band(0.95, reps)
        check(f"  coverage of +-2.262 err, phi={phi}", float((np.abs(means) < 2.262 * errs).mean()), lo, hi, "0.95")
        # two of the three criteria have a few % false alarms each; a flag that never fires gives 1.0
        check(f"  marked reliable, phi={phi}", float(np.mean([r["err_reliable"] for r in res])), 0.88, 0.985, "0.93")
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
        # lower bound only: with 200 series a correct 0.95 exceeds 0.975 in 3% of runs, so an upper
        # bound here would test the seed; an error bar that is too large fails the check above
        check(f"  coverage of +-2.262 err, {tag}", float((np.abs(means) < 2.262 * errs).mean()), 0.88, 1.0, "0.95")
        aerr = np.array([r["err_acf"] for r in res])
        check(f"  autocorrelation err / true sem (too small), {tag}", aerr.mean() / true_sem, 0.2, 0.6, "0.5-0.6")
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


def test_series_pins():
    """Exact identities of series_stats: block count, degrees of freedom and every reported field."""
    rng = rng_for(1)
    x = 5.0 + ar1(400000, 0.9, rng=rng)
    s = A.series_stats(x, dt=0.1)
    bm = np.array([b.mean() for b in np.array_split(x, 10)])
    check("pin: ERR_BLOCKS", A.ERR_BLOCKS, 10, 10, "10")
    check_ratio("pin: err = standard error of 10 block means", s["err"], bm.std(ddof=1) / math.sqrt(10), 1e-12)
    check("pin: err_dof", s["err_dof"], 9, 9, "9")
    check_true("pin: err_method names the 10 block means", s["err_method"] == "standard error of 10 block means")
    check_ratio("pin: value = mean", s["value"], x.mean(), 1e-12)
    check_ratio("pin: std", s["std"], x.std(ddof=1), 1e-12)
    check("pin: n_samples", s["n_samples"], x.size, x.size, str(x.size))
    g = A.statistical_inefficiency(x)[0]
    check_ratio("pin: g_acf = statistical inefficiency", s["g_acf"], g, 1e-12)
    check_ratio("pin: tau_acf = g / 2 * dt", s["tau_acf"], 0.5 * g * 0.1, 1e-12)
    check("pin: tau_acf / exact (0.95 for phi 0.9, dt 0.1)", s["tau_acf"] / 0.95, 0.90, 1.10, "1 (ratio)")
    check_ratio("pin: n_eff_acf = N / g", s["n_eff_acf"], x.size / g, 1e-12)
    check_ratio("pin: n_eff = std^2 / err^2", s["n_eff"], x.std(ddof=1) ** 2 / s["err"] ** 2, 1e-9)
    check_ratio("pin: err_acf = std sqrt(g / N)", s["err_acf"], x.std(ddof=1) * math.sqrt(g / x.size), 1e-12)
    check_ratio("pin: block_r1 = block_r1(x) on 40 blocks", s["block_r1"] + 2.0, A.block_r1(x, 40) + 2.0, 1e-12)
    b40 = np.array([b.mean() for b in np.array_split(x, 40)]); d40 = b40 - b40.mean()
    check_ratio("pin: block_r1 = lag-1 correlation of 40 block means", A.block_r1(x) + 2.0, float((d40[1:] * d40[:-1]).sum() / (d40 * d40).sum()) + 2.0, 1e-12)
    check_ratio("pin: trend_p = p of a straight line through the 10 block means", s["trend_p"], st.linregress(np.arange(10), bm).pvalue, 1e-9)
    check("pin: a series shorter than 160 samples is refused", raises(ValueError, A.series_stats, x[:159]), 1, 1, "1")
    # another block count on request
    s5 = A.series_stats(x, n_blocks=5)
    b5 = np.array([b.mean() for b in np.array_split(x, 5)])
    check_ratio("pin: n_blocks=5 -> standard error of 5 block means", s5["err"], b5.std(ddof=1) / math.sqrt(5), 1e-12)
    check("pin: n_blocks=5 -> err_dof", s5["err_dof"], 4, 4, "4")


def trend_levels(tstat, c=0.05, u=None):
    """Ten values = straight line + a fixed zig-zag, built so that the least-squares slope has
    exactly the t statistic `tstat` (8 degrees of freedom). The zig-zag is orthogonal to a constant
    and to the line, and neighboring residuals are negatively correlated (another pattern u can be
    given). Returns (values, slope, standard error of the slope), the last two from the
    construction, not from any fit."""
    t = np.arange(10) - 4.5
    u = np.array([1, -1, -1, 1, 1, -1, -1, 1, 1, -1.0]) if u is None else np.asarray(u, dtype=float)
    u = u - u.mean()
    u = u - (u @ t) / (t @ t) * t
    stderr = c * math.sqrt(u @ u) / math.sqrt(8 * (t @ t))
    return tstat * stderr * t + c * u, tstat * stderr, stderr


def test_reliability_criteria():
    """Each of the three criteria of the flag, alone. The series are built by hand (no random
    numbers) so that exactly one criterion decides, on either side of its threshold."""
    n = 8000                                     # 40 blocks of 200, 10 blocks of 800
    # (1) number of independent samples. A wave that alternates every block of 200 plus one that
    # alternates every 800: neighboring block means are anticorrelated and there is no trend,
    # but the autocorrelation count gives about 35 independent samples.
    x = square(n, 200) + square(n, 800)
    s = A.series_stats(x)
    check("flag, n_eff alone: N / g between 25 and 50", s["n_eff_acf"], 26, 49, "35.4")
    check("flag, n_eff alone: block correlation passes", s["block_r1"], -1.0, A.R1_LIMIT, "-0.2")
    check("flag, n_eff alone: trend test passes (p)", s["trend_p"], 0.05, 1.0, "0.63")
    check("flag, n_eff alone: marked reliable", float(s["err_reliable"]), 0, 0, "0")
    x = square(n, 400) + 0.2 * square(n, 800)
    s = A.series_stats(x)
    check("flag, n_eff alone: N / g between 50 and 100", s["n_eff_acf"], 51, 99, "59.3")
    check("flag, n_eff alone: then marked reliable", float(s["err_reliable"] and s["block_r1"] <= 0.3 and s["trend_p"] >= 0.05), 1, 1, "1")
    # (2) trend through the 10 block means. A wave that alternates every block of 200 (cancels in
    # the blocks of 800) plus 10 levels with a chosen p value of the straight-line fit.
    for tstat, p_want, rel in ((2.63, 0.0302, 0), (2.09, 0.0700, 1)):
        lv, _, _ = trend_levels(tstat)
        x = square(n, 200) + np.repeat(lv, 800)
        s = A.series_stats(x)
        p_exact = float(2 * st.t.sf(tstat, 8))
        check(f"flag, trend alone: trend_p / exact (p = {p_want})", s["trend_p"] / p_exact, 1 - 1e-6, 1 + 1e-6, "1 (ratio)")
        check(f"flag, trend alone (p = {p_want}): N / g at least 50", s["n_eff_acf"], 50, n, "125")
        check(f"flag, trend alone (p = {p_want}): block correlation passes", s["block_r1"], -1.0, A.R1_LIMIT, "-0.97")
        check(f"flag, trend alone (p = {p_want}): marked reliable", float(s["err_reliable"]), rel, rel, str(rel))
        # the flag of a derived quantity, with the mean as the function
        f = A.function_reliability(x, np.mean)
        check(f"derived flag, trend alone: trend_p / exact (p = {p_want})", f["trend_p"] / p_exact, 1 - 1e-6, 1 + 1e-6, "1 (ratio)")
        check(f"derived flag, trend alone (p = {p_want}): n_eff_min at least 50", f.get("n_eff_min") or 0.0, 50, n, "117")
        check(f"derived flag, trend alone (p = {p_want}): marked reliable", float(f["err_reliable"]), rel, rel, str(rel))
    # (3) block correlation. Levels ++-- --++ over the blocks of 200: neighbors correlated by about
    # 0.5, every block of 800 averages to the same value, and a sample-to-sample alternation keeps
    # N / g large. Mixed with levels ++-- ++-- (uncorrelated neighbors) the correlation is halved.
    slow40 = np.repeat(np.tile([1, 1, -1, -1, -1, -1, 1, 1.0], 5), 200)
    flat40 = np.repeat(np.tile([1, 1, -1, -1.0], 10), 200)
    tiny = 1e-3 * np.repeat(trend_levels(0.0)[0], 800)        # ten slightly different block means, no slope
    for mix, lo, hi, rel in ((0.0, 0.40, 0.55, 0), (1.0, 0.16, 0.29, 1)):
        x = slow40 + mix * flat40 + 3.0 * square(n, 1) + tiny
        s = A.series_stats(x)
        f = A.function_reliability(x, np.mean)
        tag = f"correlation {lo}-{hi}"
        check(f"flag, block correlation alone: block_r1 ({tag})", s["block_r1"], lo, hi, "0.47" if mix == 0 else "0.24")
        check(f"flag, block correlation alone ({tag}): N / g at least 50", s["n_eff_acf"], 50, n, "large")
        check(f"flag, block correlation alone ({tag}): trend test passes (p)", s["trend_p"], 0.05, 1.0, "1")
        check(f"flag, block correlation alone ({tag}): marked reliable", float(s["err_reliable"]), rel, rel, str(rel))
        check(f"derived flag, block correlation alone ({tag}): n_eff_min at least 50, trend passes", float((f.get("n_eff_min") or 0.0) >= 50 and f["trend_p"] >= 0.05), 1, 1, "1")
        check(f"derived flag, block correlation alone ({tag}): marked reliable", float(f["err_reliable"]), rel, rel, str(rel))
    # derived flag, number of independent samples: the same hand-built series, mean as the function
    f = A.function_reliability(square(n, 200) + square(n, 800), np.mean)
    check("derived flag, n_eff alone: n_eff_min between 25 and 50", f.get("n_eff_min") or 0.0, 26, 49, "35.4")
    check("derived flag, n_eff alone: block correlation and trend pass", float(f["block_r1"] <= 0.3 and f["trend_p"] >= 0.05), 1, 1, "1")
    check("derived flag, n_eff alone: marked reliable", float(f["err_reliable"]), 0, 0, "0")
    f = A.function_reliability(square(n, 400), np.mean)
    check("derived flag, n_eff alone: n_eff_min between 50 and 100", f.get("n_eff_min") or 0.0, 51, 99, "61.1")
    check("derived flag, n_eff alone: then marked reliable", float(f["err_reliable"]), 1, 1, "1")
    # record_n_eff: smallest count over the columns and over their squared deviations
    rng = rng_for(2)
    a, b = ar1(40000, 0.5, rng=rng), ar1(40000, 0.95, rng=rng)
    record_n_eff = getattr(A, "record_n_eff", lambda data: (float("nan"), False))
    ne, ok = record_n_eff(np.column_stack([a, b, np.full(40000, 3.0)]))
    want = min(40000 / A.statistical_inefficiency(s_)[0] for s_ in (a, b, (a - a.mean()) ** 2, (b - b.mean()) ** 2))
    check_ratio("record_n_eff: smallest N / g over columns and squared deviations", ne, want, 1e-12)
    check("record_n_eff: slow column decides, N / g / exact (39 samples per g)", ne / (40000 / 39.0), 0.65, 1.35, "1 (ratio)")
    check_true("record_n_eff: resolved", ok)
    # white noise whose amplitude changes slowly: the column itself looks independent, its square does not
    slow = ar1_tau(rng, 1, 40000, 2000.0)[0]
    y = rng.standard_normal(40000) * np.exp(slow)
    check("record_n_eff: slow amplitude seen through the squared deviations (N / g, relative to the column's own)",
          record_n_eff(y)[0] / (40000 / A.statistical_inefficiency(y)[0]), 0.0, 0.1, "0.002-0.02")
    ne, ok = record_n_eff(np.ones((500, 2)))
    check("record_n_eff: constant record -> 0 samples, not resolved", float(ne == 0.0 and not ok), 1, 1, "1")


def test_function_stats():
    # variance of AR(1): true value 1/(1-phi^2); a fluctuation-formula type of quantity
    phi, n, reps = 0.9, 40000, 500
    true = 1.0 / (1 - phi * phi)
    res = [A.function_stats(x, np.var, n_blocks=10) for x in ar1(n, phi, reps)]
    vals = np.array([r["value"] for r in res])
    errs = np.array([r["err"] for r in res])
    print(f"  [info] generator: mean of the variance / true: {vals.mean() / true:.4f}")
    # mean err over 500 against the scatter of 500 values: about 3% sampling noise, expected 0.97
    check("jackknife: err / actual scatter", errs.mean() / vals.std(ddof=1), 0.84, 1.12, "0.97")
    check("jackknife: coverage of +-1 err", float((np.abs(vals - true) < errs).mean()), 0.58, 0.74, "0.66 (t, 9 dof)")
    # for a plain mean the jackknife equals the block standard error exactly
    x = ar1(20000, 0.5)
    r = A.function_stats(x, np.mean, n_blocks=10)
    bm = np.array([b.mean() for b in np.array_split(x, 10)])
    check("jackknife of a mean / block standard error", r["err"] / (bm.std(ddof=1) / math.sqrt(10)), 0.9999, 1.0001, "1")
    # for the square of the mean the jackknife bias estimate is exactly (block standard error)^2
    r2 = A.function_stats(x, lambda d: float(np.mean(d)) ** 2)
    check_ratio("jackknife_bias of mean^2 = (block standard error)^2", r2["jackknife_bias"], bm.var(ddof=1) / 10, 1e-6)
    check("function_stats: default is 10 blocks, 9 degrees of freedom", float(r2["n_blocks"] == 10 and r2["err_dof"] == 9 and len(r2["block_values"]) == 10), 1, 1, "1")
    check_ratio("function_stats: block_values are func on consecutive blocks", r["block_values"][3], np.array_split(x, 10)[3].mean(), 1e-12)
    r5 = A.function_stats(x, np.mean, n_blocks=5)
    check("function_stats: n_blocks=5 -> err_dof 4", float(r5["err_dof"] == 4 and r5["err_method"] == "jackknife over 5 blocks"), 1, 1, "1")
    check("function_stats: a record shorter than 2 rows per block is refused", raises(ValueError, A.function_stats, x[:19], np.mean), 1, 1, "1")

    # reliability flag for a derived quantity (the variance), same three situations as for a mean
    rel = float(np.mean([r["err_reliable"] for r in res]))
    check("derived flag: stationary record marked reliable", rel, 0.86, 0.985, "about 0.92 (two tests, each with a few % false alarms)")

    def modulated(n, size, slow_phi, amp):
        """White noise whose standard deviation is exp(amp * s(t)), s a unit-variance AR(1) with
        coefficient slow_phi: the variance itself has a slow mode."""
        s_ = ar1(n, slow_phi, size) * math.sqrt(1 - slow_phi * slow_phi)
        return RNG.standard_normal((size, n)) * np.exp(amp * s_)

    n, reps = 40000, 300
    # slow mode in the variance with correlation time 2 blocks of the 40 used by the flag (2000 samples)
    res = [A.function_stats(x, np.var) for x in modulated(n, reps, math.exp(-1 / 2000.0), 0.3)]
    vals = np.array([r["value"] for r in res]); errs = np.array([r["err"] for r in res])
    check("derived flag: slow variance mode, err / actual scatter (error still fair)", errs.mean() / vals.std(ddof=1), 0.53, 1.15, "0.7")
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
    # short records of a correlated series: about 10 and about 20 independent samples. The block
    # tests alone pass most of them (the blocks are too few and too noisy to show it).
    rng = rng_for(3)
    for n, tau in ((2000, 100.0), (4000, 100.0)):
        res = [A.function_stats(x, np.var) for x in ar1_tau(rng, 150, n, tau)]
        vals = np.array([r["value"] for r in res]); errs = np.array([r["err"] for r in res])
        check(f"derived flag: {n / (2 * tau):.0f} independent samples marked reliable", float(np.mean([r["err_reliable"] for r in res])), 0.0, 0.12, "0 to 0.02")
        print(f"  [info] {n / (2 * tau):.0f} independent samples: err / actual scatter {errs.mean() / vals.std(ddof=1):.2f}")


def test_blocking():
    rng = rng_for(4)
    # the curve, level by level, against a direct calculation
    x = rng.standard_normal(64) + 0.3 * np.arange(64) % 2.0
    cur = A.blocking_curve(x, min_blocks=16)
    check("blocking curve: three levels (64, 32, 16 blocks), four columns", float(cur.shape == (3, 4)), 1, 1, "1")
    pair = 0.5 * (x[0::2] + x[1::2])
    check_ratio("blocking curve: sem at block size 1", cur[0, 2], x.std(ddof=1) / 8.0, 1e-12)
    check_ratio("blocking curve: uncertainty of the sem = sem / sqrt(2 (blocks - 1))", cur[0, 3], cur[0, 2] / math.sqrt(126.0), 1e-12)
    check_ratio("blocking curve: sem at block size 2", cur[1, 2], pair.std(ddof=1) / math.sqrt(32.0), 1e-12)
    check("blocking curve: block sizes and block counts", float(list(cur[:, 0]) == [1, 2, 4] and list(cur[:, 1]) == [64, 32, 16]), 1, 1, "1")
    # white noise: the curve is flat from the first level
    n, reps = 8192, 300
    res = [A.blocking_sem(x) for x in rng.standard_normal((reps, n))]
    sem = np.array([r[0] for r in res]); found = np.array([r[2] for r in res])
    check("blocking, white noise: plateau reported", float(found.mean()), 0.93, 1.0, "0.98")
    check("blocking, white noise: sem / exact", float(sem.mean() * math.sqrt(n)), 0.98, 1.03, "1")
    # 100 independent samples: no flat part exists. Reporting one gives an error 17% too small.
    n, phi = 8000, 0.975
    xs = ar1(n, phi, reps, rng)
    true_sem = math.sqrt(1.0 / (1 - phi * phi) * (1 + phi) / (1 - phi) / n)
    res = [A.blocking_sem(x) for x in xs]
    sem = np.array([r[0] for r in res]); found = np.array([r[2] for r in res])
    check("blocking, 100 independent samples: plateau reported", float(found.mean()), 0.0, 0.05, "0")
    check("blocking, 100 independent samples: largest sem / exact (no plateau)", float(sem.mean() / true_sem), 0.80, 1.10, "0.92")
    # 7200 independent samples: the plateau exists and is found most of the time
    n, phi, reps = 72000, math.exp(-1 / 5.0), 200
    xs = ar1(n, phi, reps, rng)
    true_sem = math.sqrt(1.0 / (1 - phi * phi) * (1 + phi) / (1 - phi) / n)
    res = [A.blocking_sem(x) for x in xs]
    sem = np.array([r[0] for r in res]); found = np.array([r[2] for r in res])
    check("blocking, 7200 independent samples: plateau reported", float(found.mean()), 0.65, 1.0, "0.85")
    check("blocking, 7200 independent samples: sem at the plateau / exact", float(sem[found].mean() / true_sem), 0.93, 1.03, "0.97")
    check("blocking: fewer samples than min_blocks -> no value", float(math.isnan(A.blocking_sem(np.arange(8.0))[0])), 1, 1, "1")


def trend_pins():
    """trend_test on hand-built values: every returned number and every branch of the status."""
    lv, slope, stderr = trend_levels(1.0, c=0.01)
    y = 2.0 + lv
    r = A.trend_test(y, value=2.0, tol=0.01)
    check_ratio("trend pin: drift = slope x 9", r["drift"], 9 * slope, 1e-9)
    check_ratio("trend pin: drift_err (negatively correlated residuals: no correction)", r["drift_err"], 9 * stderr, 1e-9)
    check_ratio("trend pin: drift_err_independent", r.get("drift_err_independent", 0.0), 9 * stderr, 1e-9)
    check("trend pin: corr_factor", r.get("corr_factor") or 0.0, 1.0, 1.0, "1")
    check_ratio("trend pin: drift_rel = drift / value", r["drift_rel"], 9 * slope / 2.0, 1e-9)
    check_ratio("trend pin: drift_resolution_rel = t(97.5%, 8) x drift_err / value", r["drift_resolution_rel"], T8 * 9 * stderr / 2.0, 1e-9)
    check_ratio("trend pin: p_value (t = 1, 8 degrees of freedom)", r["p_value"], 2 * st.t.sf(1.0, 8), 1e-9)
    check("trend pin: n_blocks and tol_rel", float(r["n_blocks"] == 10 and r["tol_rel"] == 0.01), 1, 1, "1")
    r0 = A.trend_test(y, tol=0.01)
    check_ratio("trend pin: without value the mean of the blocks is the reference", r0["drift_rel"], 9 * slope / y.mean(), 1e-9)
    r = A.trend_test(y[::-1], value=2.0)
    check_ratio("trend pin: falling values give a negative drift", r["drift"], -9 * slope, 1e-9)
    check("trend pin: fewer than 4 blocks refused", raises(ValueError, A.trend_test, [1.0, 2.0, 3.0]), 1, 1, "1")
    # 'converged': |drift| + t x err must fit inside the tolerance (here t x err is the larger part)
    reach = (9 * slope + T8 * 9 * stderr) / 2.0
    r = A.trend_test(y, value=2.0, tol=1.02 * reach)
    check_true("trend status: drift and its 95% interval just inside the tolerance -> converged", r["status"] == "converged")
    check_true("trend status: converged has no reason", r.get("reason", "?") == "")
    r = A.trend_test(y, value=2.0, tol=0.98 * reach)
    check_true("trend status: interval reaches just beyond the tolerance -> undetermined", r["status"] == "undetermined")
    check_true("trend status: reason says the interval reaches beyond the tolerance", "95% interval" in r.get("reason", ""))
    r = A.trend_test(y, value=2.0, tol=0.5 * 9 * slope / 2.0)
    check_true("trend status: drift above the tolerance, not significant -> undetermined", r["status"] == "undetermined")
    check_true("trend status: reason says not statistically significant", "not statistically significant" in r.get("reason", ""))
    # 'drifting': |drift| > t(97.5%, 8 dof) x err = 2.306 x err, and above the tolerance
    for tstat, want in ((2.28, "undetermined"), (2.33, "drifting")):
        r = A.trend_test(2.0 + trend_levels(tstat, c=0.01)[0], value=2.0, tol=0.0)
        check_true(f"trend status: t = {tstat} against 2.306, tol 0 -> {want}", r["status"] == want)
    lv, slope, stderr = trend_levels(5.0, c=0.01)
    r = A.trend_test(2.0 + lv, value=2.0, tol=1.05 * 9 * slope / 2.0)
    check_true("trend status: significant drift just inside the tolerance is not 'drifting'", r["status"] == "undetermined")
    r = A.trend_test(2.0 + lv, value=2.0, tol=0.95 * 9 * slope / 2.0)
    check_true("trend status: significant drift just outside the tolerance -> drifting", r["status"] == "drifting")
    r = A.trend_test(2.0 + lv, value=2.0, tol=0.5)
    check_true("trend status: significant drift far inside the tolerance -> converged", r["status"] == "converged")
    # residuals correlated by 0.32 (a wave of period 5 blocks; below the slow-mode limit of 0.4):
    # the error enlarged by the correlation factor decides 'drifting' and 'converged'
    wave = np.sin(2 * math.pi * np.arange(10) / 5.0 + 0.3)
    lv, slope, stderr = trend_levels(1.0, c=0.01, u=wave)
    r = A.trend_test(2.0 + lv, value=2.0, tol=0.0)
    fac = INFLATION(0.3233, 10, 1)
    check("trend, correlation 0.32: block_corr", r.get("block_corr") or 0.0, 0.322, 0.325, "0.3233")
    check("trend, correlation 0.32: corr_factor", r.get("corr_factor") or 0.0, 1.36, 1.37, "1.364")
    check_true("trend, correlation 0.32: slow_mode not set", r.get("slow_mode") is False)
    r = A.trend_test(2.0 + trend_levels(T8 * (1 + fac) / 2, c=0.01, u=wave)[0], value=2.0, tol=0.0)
    check_true("trend, correlation 0.32: significant by the plain error only -> undetermined", r["status"] == "undetermined")
    r = A.trend_test(2.0 + trend_levels(T8 * fac * 1.03, c=0.01, u=wave)[0], value=2.0, tol=0.0)
    check_true("trend, correlation 0.32: significant by the corrected error -> drifting", r["status"] == "drifting")
    reach_plain, reach_corr = (9 * slope + T8 * 9 * stderr) / 2.0, (9 * slope + T8 * fac * 9 * stderr) / 2.0
    r = A.trend_test(2.0 + lv, value=2.0, tol=0.5 * (reach_plain + reach_corr))
    check_true("trend, correlation 0.32: inside the tolerance by the plain error only -> undetermined", r["status"] == "undetermined")
    r = A.trend_test(2.0 + lv, value=2.0, tol=1.02 * reach_corr)
    check_true("trend, correlation 0.32: inside the tolerance by the corrected error -> converged", r["status"] == "converged")
    # identical values and values that are not numbers (they used to give a silent 'undetermined')
    r = A.trend_test([3.0] * 10, tol=0.01)
    check_true("trend: identical block values -> converged with zero drift", r["status"] == "converged" and r["drift"] == 0.0 and r["drift_err"] == 0.0)
    check_true("trend: identical block values: p_value 1 and the reason says so", r["p_value"] == 1.0 and "equal" in r.get("reason", ""))
    for bad, what in ((float("nan"), "NaN"), (float("inf"), "inf")):
        v = [1.0, 1.1, bad, 1.0, 1.2, 1.1, 1.0, 1.1, 1.2, 1.0]
        r = A.trend_test(v)
        check_true(f"trend: a {what} block value -> undetermined, and the reason names it", r["status"] == "undetermined" and "not a finite number" in r.get("reason", ""))
    r = A.trend_test([1.0, 1.1, 1.0, 1.2, 1.1, 1.0], value=float("nan"))
    check_true("trend: a NaN reference value -> undetermined, and the reason names it", r["status"] == "undetermined" and "not a finite number" in r.get("reason", ""))
    # neighboring values correlated: a smooth bump on top of a line (10 values, no finer values given)
    j = np.arange(10)
    bump = np.sin(math.pi * j / 9.0)
    y = 100.0 + bump
    r = A.trend_test(y, value=100.0, tol=0.0)
    t = j - 4.5
    res = (y - y.mean()) - ((y - y.mean()) @ t) / (t @ t) * t
    r_want = float((res[1:] * res[:-1]).sum() / (res * res).sum())
    check_ratio("trend, correlated values: block_corr = lag-1 correlation of the residuals", r.get("block_corr") or 0.0, r_want, 1e-9)
    check_true("trend, correlated values: slow_mode set (correlation above 0.4)", r_want > 0.4 and r.get("slow_mode") is True)
    check("trend, correlated values: block_corr_values", r.get("block_corr_values", 0), 10, 10, "10")
    check_ratio("trend, correlated values: corr_factor = AR(1) factor at that correlation", r.get("corr_factor") or 0.0, INFLATION(r_want, 10, 1), 1e-9)
    check_ratio("trend, correlated values: drift_err = plain error x corr_factor", r["drift_err"], r.get("drift_err_independent", 0.0) * (r.get("corr_factor") or 0.0), 1e-9)
    check_true("trend, slow mode: tol 0 -> undetermined, reason names the correlation", r["status"] == "undetermined" and "correlated" in r.get("reason", ""))
    # slow mode: 'converged' only when the drift fits inside the tolerance with the largest factor
    # the test uses (correlation TREND_R1_MAX), not with the factor of the measured correlation
    fmax = INFLATION(A.TREND_R1_MAX, 10, 1)
    check_ratio("trend, slow mode: corr_factor_max = AR(1) factor at the largest correlation used", r.get("corr_factor_max") or 0.0, fmax, 1e-9)
    check_true("trend, slow mode: the largest factor is above the measured one", fmax > (r.get("corr_factor") or 9e9))
    reach_meas = (abs(r["drift"]) + T8 * r["drift_err"]) / 100.0
    reach_max = (abs(r["drift"]) + T8 * r["drift_err_independent"] * fmax) / 100.0
    r2 = A.trend_test(y, value=100.0, tol=0.5 * (reach_meas + reach_max))
    check_true("trend, slow mode: inside the tolerance by the measured factor only -> undetermined",
               r2["status"] == "undetermined" and "correlated" in r2.get("reason", ""))
    r2 = A.trend_test(y, value=100.0, tol=0.98 * reach_max)
    check_true("trend, slow mode: just outside the tolerance by the largest factor -> undetermined", r2["status"] == "undetermined")
    r2 = A.trend_test(y, value=100.0, tol=1.02 * reach_max)
    check_true("trend, slow mode: inside the tolerance by the largest factor -> converged, no reason given",
               r2["status"] == "converged" and r2.get("reason") == "" and r2.get("slow_mode") is True)
    r2 = A.trend_test(y, value=100.0, tol=0.5)
    check_true("trend, slow mode: a 1% bump against a 50% tolerance -> converged", r2["status"] == "converged")
    # the same bump on a rise of 10: fitted change 10, plain 95% interval about +-0.85
    y = 100.0 + bump + 10.0 * j / 9.0
    r = A.trend_test(y, value=100.0, tol=0.01)
    lo_end = abs(r["drift"]) - T8 * r.get("drift_err_independent", 0.0)
    check("trend, slow mode: lower end of the plain interval of the change", lo_end, 8.9, 9.4, "9.15")
    check_true("trend, slow mode: whole plain interval outside the tolerance (1) -> drifting", r["status"] == "drifting" and r.get("slow_mode") is True)
    check_ratio("trend, slow mode: p_value from the corrected error", r["p_value"], 2 * st.t.sf(abs(r["drift"]) / r["drift_err"], 8), 1e-9)
    r = A.trend_test(y, value=100.0, tol=1.02 * lo_end / 100.0)
    check_true("trend, slow mode: interval reaches just inside the tolerance -> undetermined", r["status"] == "undetermined")
    r = A.trend_test(y, value=100.0, tol=0.98 * lo_end / 100.0)
    check_true("trend, slow mode: interval just outside the tolerance -> drifting", r["status"] == "drifting")
    # finer values: used for the correlation when they fit the blocks, ignored otherwise
    lv = 2.0 + trend_levels(1.0, c=0.01)[0]
    fine = np.repeat(lv, 4) + 0.02 * np.tile([1.0, 1.0, -1.0, -1.0], 10)
    r = A.trend_test(lv, value=2.0, fine_values=fine)
    tf = np.arange(40) - 19.5
    resf = (fine - fine.mean()) - ((fine - fine.mean()) @ tf) / (tf @ tf) * tf
    rf = float((resf[1:] * resf[:-1]).sum() / (resf * resf).sum())
    check("trend, finer values: block_corr_values", r.get("block_corr_values", 0), 40, 40, "40")
    check_ratio("trend, finer values: block_corr from the 40 finer values", r.get("block_corr") or 0.0, rf, 1e-9)
    phi = (rf + 2.0 / 40) / (1.0 - 4.0 / 40)
    check_ratio("trend, finer values: bias-corrected correlation in the factor", r.get("corr_factor") or 0.0, INFLATION(phi, 10, 4), 1e-9)
    for name, f in (("wrong length", fine[:35]), ("NaN inside", np.where(np.arange(40) == 7, np.nan, fine)), ("all equal", np.ones(40)), ("as many as the blocks", lv)):
        r = A.trend_test(lv, value=2.0, fine_values=f)
        check(f"trend, finer values unusable ({name}): block values used", r.get("block_corr_values", 0), 10, 10, "10")
    # a noise-free line: exact drift, zero error, no spurious correlation from rounding
    r = A.trend_test(1.0 + 0.01 * j, value=1.0, tol=0.01)
    check_true("trend: noise-free line -> drifting, corr_factor 1", r["status"] == "drifting" and (r.get("corr_factor") or 0.0) == 1.0)


def test_trend():
    phi, n, reps = 0.9, 40000, 500
    sd = math.sqrt(1.0 / (1 - phi * phi))
    base = 100.0
    # stationary: false alarms at most about alpha
    st_ = [A.series_convergence(base + x, tol=0.0) for x in ar1(n, phi, reps)]
    check("trend: false 'drifting' rate on stationary data (tol=0)", float(np.mean([s["status"] == "drifting" for s in st_])), 0.0, 0.09, "0.05")
    # stationary and precise: converged
    st_ = [A.series_convergence(base + x, tol=0.01) for x in ar1(n, phi, 200)]
    check("trend: stationary, tol 1% -> 'converged' rate", float(np.mean([s["status"] == "converged" for s in st_])), 0.98, 1.0, "1")
    # relaxing: mean falls by 5% of base over the record (exponential, time constant N/3)
    t = np.arange(n)
    relax = 5.0 * np.exp(-t / (n / 3.0))
    st_ = [A.series_convergence(base + relax + x, tol=0.01) for x in ar1(n, phi, 200)]
    check("trend: 5% relaxation -> 'drifting' rate", float(np.mean([s["status"] == "drifting" for s in st_])), 0.98, 1.0, "1")
    d = np.array([s["drift"] for s in st_])
    blocks = np.array([b.mean() for b in np.array_split(relax, 10)])
    exp_drift = np.polyfit(np.arange(10), blocks, 1)[0] * 9
    check("trend: fitted drift / exact drift of the relaxation", d.mean() / exp_drift, 0.97, 1.03, "1")
    # noisy: scatter far above the tolerance and no drift -> undetermined
    st_ = [A.series_convergence(base + 300 * x / sd, tol=0.001) for x in ar1(2000, phi, 800)]
    check("trend: noisy record, tol 0.1% -> 'undetermined' rate", float(np.mean([s["status"] == "undetermined" for s in st_])), 0.90, 1.0, "~0.95")
    check_true("trend: every 'undetermined' carries a reason", all(s.get("reason") for s in st_ if s["status"] == "undetermined"))
    # the convergence curve: func on the first 10%, 20%, ... of the record
    x = base + ar1(n, phi) + np.linspace(0.0, 50.0, n)
    c = A.series_convergence(x)["curve"]
    check("curve: last point equals the full mean (difference)", abs(c[-1][1] - x.mean()), 0.0, 1e-12, "0")
    check("curve: first point equals the mean of the first 10% (difference)", abs(c[0][1] - x[:n // 10].mean()), 0.0, 1e-9, "0")
    check("curve: fractions 0.1 ... 1.0", float([p[0] for p in c] == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]), 1, 1, "1")
    c = A.convergence_curve(x, np.max, fractions=(0.25, 0.5))
    check("curve: other fractions and another function (difference)", abs(c[0][1] - x[:n // 4].max()) + abs(c[1][1] - x[:n // 2].max()), 0.0, 1e-9, "0")
    trend_pins()


def bed(rng, reps, slow_blocks, n=72000, sd_slow=0.002):
    """The slow-mode test bed: value 1.0, fast AR(1) (correlation time 10 samples, sd 0.004) plus a
    slow AR(1) (sd sd_slow) whose correlation time is slow_blocks of the 10 blocks (0: none)."""
    x = 1.0 + 0.004 * ar1_tau(rng, reps, n, 10.0)
    if slow_blocks:
        x += sd_slow * ar1_tau(rng, reps, n, slow_blocks * n / 10.0)
    return x


def test_trend_slow_modes():
    """Block means correlated by a slow mode. A least-squares error that takes the blocks as
    independent calls 20 to 40% of such stationary records 'drifting' and passes a drift of the
    size of the tolerance as 'converged' in 11 to 18%."""
    rng = rng_for(5)
    n, tol, reps = 72000, 0.005, 300
    ramp = np.arange(n) / (n - 1.0)
    ramp_fit = np.polyfit(np.arange(10), [b.mean() for b in np.array_split(ramp, 10)], 1)[0] * 9

    def rates(xs, tol_, drift=0.0):
        lab = [A.series_convergence(x + ramp * (drift / ramp_fit), tol=tol_) for x in xs]
        return {k: float(np.mean([s["status"] == k for s in lab])) for k in ("converged", "drifting", "undetermined")}, lab

    for slow_blocks in (1, 3):
        xs = np.concatenate([bed(rng, 100, slow_blocks) for _ in range(reps // 100)])
        tag = f"slow mode of {slow_blocks} block{'s' if slow_blocks > 1 else ''}"
        ra, lab = rates(xs, 0.0)
        check(f"trend, {tag}: stationary called 'drifting' (tol 0)", ra["drifting"], 0.0, 0.08, "0.01-0.03")
        check(f"trend, {tag}: slow_mode set", float(np.mean([s.get("slow_mode", False) for s in lab])), 0.88, 1.0, "0.96")
        rb, _ = rates(xs, tol, tol)
        check(f"trend, {tag}: drift = tol called 'converged'", rb["converged"], 0.0, 0.05, "0.01")
        rd, _ = rates(xs, tol, 3 * tol)
        check(f"trend, {tag}: drift = 3 tol called 'drifting'", rd["drifting"], 0.95, 1.0, "0.99")
    # no slow mode: the correction must leave clean records alone
    xs = np.concatenate([bed(rng, 100, 0) for _ in range(reps // 100)])
    ra, lab = rates(xs, 0.0)
    check("trend, fast noise only: slow_mode set", float(np.mean([s.get("slow_mode", False) for s in lab])), 0.0, 0.02, "0.001")
    check("trend, fast noise only: stationary called 'drifting' (tol 0)", ra["drifting"], 0.0, 0.10, "0.05")
    check("trend, fast noise only: block_corr_values (40 finer blocks)", float(np.mean([s.get("block_corr_values", 0) for s in lab])), 40, 40, "40")
    rc, _ = rates(xs, tol)
    check("trend, fast noise only: stationary called 'converged' (tol 0.5%)", rc["converged"], 0.99, 1.0, "1")
    # a hard case for the power: tolerance of twice the standard deviation of one block mean
    # (0.004 sqrt(g / 7200) with g = 20.0 for a correlation time of 10 samples)
    sb = 0.004 * math.sqrt((1 + math.exp(-0.1)) / (1 - math.exp(-0.1)) / (n / 10))
    rh, _ = rates(xs, 2.0 * sb, 3 * 2.0 * sb)
    check("trend, fast noise only: drift = 3 tol, tol = 2 block sd, called 'drifting'", rh["drifting"], 0.97, 1.0, "0.998")
    # slower than the record: one run cannot show it. Known limit, printed.
    xs = np.concatenate([bed(rng, 100, 30) for _ in range(2)])
    ra, lab = rates(xs, 0.0)
    print(f"  [info] slow mode of 30 blocks (3 record lengths): stationary called 'drifting' {ra['drifting']:.2f}, "
          f"slow_mode set {np.mean([s.get('slow_mode', False) for s in lab]):.2f}")
    # the factor itself: fitted slope through 10 means of 4 AR(1) values each, 20000 times
    for phi, k in ((0.6, 4), (0.5, 1)):
        f = ar1(10 * k, phi, 20000, rng)
        y = f.reshape(20000, 10, k).mean(axis=2)
        t = np.arange(10) - 4.5
        slope = (y - y.mean(axis=1, keepdims=True)) @ t / (t @ t)
        res = y - y.mean(axis=1, keepdims=True) - slope[:, None] * t
        se2 = (res ** 2).sum(axis=1) / 8 / (t @ t)
        check(f"trend factor: scatter of the slope / plain error, AR(1) {phi}, {k} per block, / factor",
              slope.std() / math.sqrt(se2.mean()) / INFLATION(phi, 10, k), 0.97, 1.03, "1 (ratio)")
    check("trend factor: no correlation -> 1", INFLATION(0.0, 10, 4), 1.0, 1.0, "1")
    check("trend factor: negative correlation -> 1 (never shrinks the error)", INFLATION(-0.3, 10, 1), 1.0, 1.0, "1")
    check("trend factor: long-record formula / exact at 400 blocks", INFLATION(0.5, 600, 4) / INFLATION(0.5, 400, 4), 0.98, 1.02, "1 (ratio)")
    # block values only (the way calc_Kfluct.py calls it): 20 values, neighbors correlated by 0.6
    v = 1.0 + 0.01 * ar1(20, 0.6, 1500, rng)
    lab = [A.trend_test(y, value=1.0, tol=0.0)["status"] for y in v]
    check("trend, 20 block values correlated by 0.6: stationary called 'drifting'", float(np.mean([s == "drifting" for s in lab])), 0.0, 0.22, "0.15 (0.30 uncorrected)")
    v = 1.0 + 0.01 * rng.standard_normal((1500, 20))
    lab = [A.trend_test(y, value=1.0, tol=0.0)["status"] for y in v]
    check("trend, 20 independent block values: stationary called 'drifting'", float(np.mean([s == "drifting" for s in lab])), 0.02, 0.075, "0.045")
    # the functions that prepare the finer values
    x = 1.0 + 0.01 * ar1(4000, 0.5, rng=rng)
    check("series_convergence: 40 finer blocks used", A.series_convergence(x).get("block_corr_values", 0), 40, 40, "40")
    check("series_convergence: record too short for finer blocks -> the 10 block values", A.series_convergence(x[:60]).get("block_corr_values", 0), 10, 10, "10")
    fs = A.function_stats(x, np.var, n_blocks=5)
    fc = A.function_convergence(x, np.var, fs["value"], fs["block_values"], tol=0.05)
    check("function_convergence: 4 finer blocks per block (5 blocks -> 20)", fc.get("block_corr_values", 0), 20, 20, "20")
    fine = [float(np.var(b)) for b in np.array_split(x, 20)]
    check_ratio("function_convergence: same result as trend_test with func on the finer blocks", fc["drift_err"],
                A.trend_test(fs["block_values"], value=fs["value"], tol=0.05, fine_values=fine)["drift_err"], 1e-12)
    check("function_convergence: curve from the start of the record (difference)", abs(fc["curve"][0][1] - np.var(x[:400])), 0.0, 1e-12, "0")
    fc = A.function_convergence(x[:60], np.var, 1.0, [float(np.var(b)) for b in np.array_split(x[:60], 5)])
    check("function_convergence: fewer than 4 rows per finer block -> block values", fc.get("block_corr_values", 0), 5, 5, "5")


def exact_sem(n, phi):
    """Exact standard error of the mean of n samples of the AR(1) process (not the long-record limit)."""
    k = np.arange(1, n)
    return math.sqrt(1.0 / (1 - phi * phi) / n * (1 + 2 * ((1 - k / n) * phi ** k).sum()))


def test_equilibration():
    phi, n, reps = 0.9, 40000, 100
    t = np.arange(n)
    tau = 2000.0
    t0s, bias_cut, rel_raw, ident = [], [], [], []
    for x in ar1(n, phi, reps):
        y = x + 25.0 * np.exp(-t / tau)          # transient of about 11 standard deviations
        t0, g, neff = A.detect_equilibration(y)
        r = A.series_stats(y[t0:])
        t0s.append(t0)
        bias_cut.append(r["value"] / r["err"])
        rel_raw.append(A.series_stats(y)["err_reliable"])
        ident.append(abs(g / A.statistical_inefficiency(y[t0:])[0] - 1) + abs(neff / ((n - t0) / g) - 1))
    check("equilibration: median start / transient time constant", float(np.median(t0s)) / tau, 2.0, 8.0, "a few")
    check("equilibration: |mean after cut| / err, median", float(np.median(np.abs(bias_cut))), 0.0, 1.6, "about 0.7 unbiased")
    check("equilibration: without the cut the error is marked reliable", float(np.mean(rel_raw)), 0.0, 0.05, "0")
    check("equilibration: g and n_eff returned belong to the kept part (largest difference)", float(np.max(ident)), 0.0, 1e-12, "0")
    t0 = [A.detect_equilibration(x)[0] for x in ar1(n, phi, 60)]
    check("equilibration: stationary data, median start / N", float(np.median(t0)) / n, 0.0, 0.1, "0")
    check("equilibration: stationary data, fraction with any cut", float(np.mean(np.array(t0) > 0)), 0.0, 0.05, "0")
    # stationary records with few independent samples. Picking the start that makes the rest look
    # least correlated cut 41% and 48% of such records, and the error bar of the kept part was
    # 12% and 32% too small.
    rng = rng_for(6)
    for neff in (50, 25):
        g = 6000.0 / neff
        phi = (g - 1) / (g + 1)
        xs = ar1(6000, phi, 150, rng)
        cut = [A.detect_equilibration(x)[0] for x in xs]
        # measured on 1000 records: 0.001 to 0.003 (50 samples) and 0.013 to 0.020 (25 samples)
        check(f"equilibration: stationary, {neff} independent samples, fraction cut", float(np.mean(np.array(cut) > 0)), 0.0, 0.08, "0.002, 0.02")
        # the error bar with the detected start against the error bar of the whole record, same series
        errs = np.array([A.series_stats(x[c:])["err"] for x, c in zip(xs, cut)])
        whole = np.array([A.series_stats(x)["err"] for x in xs])
        check(f"equilibration: stationary, {neff} independent samples, rms err after the cut / without", math.sqrt((errs ** 2).mean() / (whole ** 2).mean()), 0.985 if neff == 50 else 0.975, 1.02, "1 (0.96, 0.94 before)")
        print(f"  [info] {neff} independent samples: rms err of the whole record / exact {math.sqrt((whole ** 2).mean()) / exact_sem(6000, phi):.2f}")
    # a long transient: the start lies past the first quarter of the record and is still found
    n, tau = 40000, 4000.0
    t = np.arange(n)
    t0s = [A.detect_equilibration(x + 250.0 * np.exp(-t / tau))[0] for x in ar1(n, 0.9, 16, rng)]
    check("equilibration: long, large transient (time constant N/10), median start / N", float(np.median(t0s)) / n, 0.35, 0.75, "0.5")
    # a large transient on a short record (20 independent samples) must still be cut: leaving it in
    # would bias the mean by one standard deviation of the data. A rule that refuses every start
    # with fewer than 50 independent samples behind it cuts 1% of these records.
    g = 6000.0 / 20
    phi = (g - 1) / (g + 1)
    xs = ar1(6000, phi, 80, rng) + 20.0 * math.sqrt(1 / (1 - phi * phi)) * np.exp(-np.arange(6000) / 300.0)
    cut = np.array([A.detect_equilibration(x)[0] for x in xs])
    check("equilibration: transient of 20 sd on a record of 20 independent samples, fraction cut", float(np.mean(cut > 0)), 0.80, 1.0, "0.94")
    check("equilibration: same records, mean after the cut / sd of the data", float(np.mean([x[c:].mean() for x, c in zip(xs, cut)])) * math.sqrt(1 - phi * phi), -0.25, 0.45, "0.1 (1.0 uncut)")
    # a pure step: the first tenth of the record sits 5 standard deviations higher
    xs = ar1(20000, 0.9, 20, rng)
    xs[:, :2000] += 5.0 * math.sqrt(1 / 0.19)
    t0s = np.array([A.detect_equilibration(x)[0] for x in xs])
    check("equilibration: step after 10% of the record, median start / step position", float(np.median(t0s)) / 2000.0, 0.95, 1.6, "1.0-1.3")


def test_ensemble():
    v = [1.0, 2.0, 3.0, 4.0, 6.0]
    e = A.ensemble_stats(v)
    check("ensemble: mean", e["mean"], 3.2 - 1e-12, 3.2 + 1e-12, "3.2")
    check("ensemble: std", e["std"], 1.923538 - 1e-5, 1.923538 + 1e-5, "1.923538")
    check("ensemble: sem", e["sem"], 0.860233 - 1e-5, 0.860233 + 1e-5, "0.860233")
    check("ensemble: ci95 (t=2.776445)", e["ci95"], 2.388389 - 1e-4, 2.388389 + 1e-4, "2.388389")
    check("ensemble: n", e["n"], 5, 5, "5")
    # coverage of the 95% interval for n = 5 normal samples (20000 ensembles: sampling sd 0.0015)
    d = RNG.normal(10.0, 2.0, size=(20000, 5))
    es = [A.ensemble_stats(r) for r in d]
    cov = np.mean([abs(s["mean"] - 10.0) < s["ci95"] for s in es])
    check("ensemble: coverage of ci95, n=5", float(cov), 0.94, 0.96, "0.95")
    # chi-square: single-run errors equal to the true scatter -> explained in about 95% of cases
    ok = np.mean([A.ensemble_stats(r, [2.0] * 5)["scatter_explained_by_single_run_error"] for r in d[:4000]])
    check("ensemble: scatter explained when errors are right", float(ok), 0.93, 0.97, "0.95")
    # single-run errors three times too small: exact rate is P(chi2_4 < 9.488/9) = 0.0985, so with
    # five runs the test misses a threefold underestimate one time in ten
    ok = np.mean([A.ensemble_stats(r, [2.0 / 3] * 5)["scatter_explained_by_single_run_error"] for r in d[:4000]])
    check("ensemble: scatter explained when errors are 3x too small", float(ok), 0.08, 0.12, "0.0985")
    # ten times too small: exact rate P(chi2_4 < 9.488/100) = 0.0011
    # (all 20000 ensembles: 22 expected, the bound is 60)
    ok = np.mean([A.ensemble_stats(r, [0.2] * 5)["scatter_explained_by_single_run_error"] for r in d])
    check("ensemble: scatter explained when errors are 10x too small", float(ok), 0.0, 0.003, "0.0011")
    rr = np.mean([A.ensemble_stats(r, [2.0] * 5)["scatter_ratio"] for r in d[:4000]])
    check("ensemble: scatter ratio when errors are right", float(rr), 0.90, 1.0, "0.94 (c4)")
    check("ensemble: n=1 gives no error (nan)", float(math.isnan(A.ensemble_stats([1.0])["sem"])), 1, 1, "1")
    check_true("ensemble: n=1 gives no chi-square", "chi2_p" not in A.ensemble_stats([1.0], [0.1]))
    check_true("ensemble: an error of zero or NaN -> no chi-square", "chi2_p" not in A.ensemble_stats([1.0, 2.0], [0.1, 0.0])
               and "chi2_p" not in A.ensemble_stats([1.0, 2.0], [0.1, float("nan")]))

    # --- unequal single-run errors: chi-square is taken about the inverse-variance weighted mean
    v = np.array([10.0, 10.2, 13.0]); err = np.array([0.1, 0.1, 3.0])
    w = 1 / err ** 2
    wm = float((w * v).sum() / w.sum())
    chi2 = float((w * (v - wm) ** 2).sum())                       # 2.93; about the plain mean it is 189
    e = A.ensemble_stats(v, err)
    check_ratio("ensemble, unequal errors: weighted_mean", e.get("weighted_mean", 0.0), wm, 1e-12)
    check_ratio("ensemble, unequal errors: mean stays the plain mean", e["mean"], v.mean(), 1e-12)
    check_ratio("ensemble, unequal errors: chi2_red about the weighted mean", e["chi2_red"], chi2 / 2, 1e-9)
    check_ratio("ensemble, unequal errors: chi2_p (2 degrees of freedom: exp(-chi2/2))", e["chi2_p"], math.exp(-chi2 / 2), 1e-9)
    check_true("ensemble, unequal errors: scatter explained (p = 0.23)", e["scatter_explained_by_single_run_error"])
    check_ratio("ensemble, unequal errors: err_single_rms", e["err_single_rms"], math.sqrt((err ** 2).mean()), 1e-12)
    check_ratio("ensemble, unequal errors: scatter_ratio = std / err_single_rms", e["scatter_ratio"], v.std(ddof=1) / math.sqrt((err ** 2).mean()), 1e-12)
    check("ensemble, exact errors: chi2_red_expected", e.get("chi2_red_expected", 0.0), 1.0, 1.0, "1")
    check_true("ensemble, exact errors: method says the errors are taken as exact", "taken as exact" in e.get("chi2_p_method", "") and "bootstrap" not in e.get("chi2_p_method", ""))
    # the threshold: two runs 2.170 and 2.576 combined errors apart give p = 0.03 and p = 0.01
    e = A.ensemble_stats([0.0, 2.170 * math.sqrt(2)], [1.0, 1.0])
    check("ensemble: p = 0.03 (two runs)", e["chi2_p"], 0.0299, 0.0301, "0.0300")
    check_true("ensemble: p = 0.03 -> scatter not explained (threshold 0.05)", not e["scatter_explained_by_single_run_error"])
    e = A.ensemble_stats([0.0, 1.9 * math.sqrt(2)], [1.0, 1.0])
    check_true("ensemble: p = 0.057 -> scatter explained", e["scatter_explained_by_single_run_error"] and 0.057 < e["chi2_p"] < 0.058)
    # rejection rate when nothing is wrong, exact errors that differ by 10x between runs
    rng = rng_for(7)
    sig = 10.0 ** (np.arange(5) / 4.0)
    vv = rng.standard_normal((4000, 5)) * sig
    rej = np.mean([not A.ensemble_stats(r, sig)["scatter_explained_by_single_run_error"] for r in vv])
    lo, hi = rate_band(0.05, 4000)
    check("ensemble, exact errors 1 to 10: 'not explained' when nothing is wrong", float(rej), lo, hi, "0.05 (0.40 about the plain mean)")

    # --- single-run errors that are themselves estimates (err_dof)
    for dof, rate in ((9, 0.05), (4, 0.05)):
        vv = rng.standard_normal((2500, 5)) * sig
        ee = sig * np.sqrt(rng.chisquare(dof, (2500, 5)) / dof)
        out = [A.ensemble_stats(a, b, err_dof=dof) for a, b in zip(vv, ee)]
        rej = np.mean([not o["scatter_explained_by_single_run_error"] for o in out])
        lo, hi = rate_band(rate, 2500, 4.5)
        check(f"ensemble, errors with {dof} dof, 1 to 10: 'not explained' when nothing is wrong", float(rej), lo, hi, "0.05")
        exact = np.mean([A.ensemble_stats(a, b)["chi2_p"] < 0.05 for a, b in zip(vv[:1000], ee[:1000])])
        print(f"  [info] the same ensembles with the errors taken as exact (err_dof not given): {exact:.3f}")
        if dof == 9:        # with 4 degrees of freedom chi2_red has no finite variance, so its mean is not a stable check
            ratio = np.mean([o["chi2_red"] for o in out]) / np.mean([o["chi2_red_expected"] for o in out])
            check(f"ensemble, errors with {dof} dof: mean chi2_red / mean chi2_red_expected", float(ratio), 0.85, 1.15, "1")
    vv = rng.standard_normal((2500, 5)) * 2.0
    ee = 2.0 * np.sqrt(rng.chisquare(4, (2500, 5)) / 4)
    out = [A.ensemble_stats(a, b, err_dof=4) for a, b in zip(vv, ee)]
    # measured 0.039 to 0.045 over many ensembles; the range allows 4 sampling standard deviations (0.004)
    check("ensemble, equal errors with 4 dof: 'not explained' when nothing is wrong", float(np.mean([o["chi2_p"] < 0.05 for o in out])), 0.022, 0.070, "0.04 (0.24 as exact)")
    check("ensemble, equal errors with 4 dof: chi2_red_expected", float(np.mean([o["chi2_red_expected"] for o in out])), 1.4, 1.9, "1.6")
    # power, n = 5, 4 dof: between-run scatter 3 times the single-run error
    vv = rng.standard_normal((1500, 5)) * 3.0
    ee = np.sqrt(rng.chisquare(4, (1500, 5)) / 4)
    lo, hi = rate_band(0.795, 1500, 4.5)
    check("ensemble, 4 dof: scatter 3x the single-run error called 'not explained'", float(np.mean([A.ensemble_stats(a, b, err_dof=4)["chi2_p"] < 0.05 for a, b in zip(vv, ee)])), lo, hi, "0.80")
    # the p value is a fixed function of its inputs: fixed-seed draws, the same on every call
    args = ([1.0, 2.0, 3.0, 4.0, 6.0], [1.0, 1.5, 2.0, 1.0, 1.2])
    a = A.ensemble_stats(*args, err_dof=[9, 9, 4, 4, 9])
    b = A.ensemble_stats(*args, err_dof=[9, 9, 4, 4, 9])
    check_true("ensemble, err_dof: the same inputs give the same output on every call", a == b)
    getattr(A, "_CHI2_STREAMS", {}).clear()
    c = A.ensemble_stats(*args, err_dof=[9, 9, 4, 4, 9])
    check_true("ensemble, err_dof: and after the stored draws are thrown away", a == c)
    check("ensemble, err_dof: p for one fixed input (20000 fixed draws)", a["chi2_p"], 0.0937, 0.0941, "0.09390")
    check_true("ensemble, err_dof: method names the bootstrap and the degrees of freedom",
               "bootstrap" in a.get("chi2_p_method", "") and "4/9 degrees of freedom" in a.get("chi2_p_method", ""))
    check_true("ensemble, err_dof: an ordinary p is not called an upper bound", "upper bound" not in a.get("chi2_p_method", ""))
    far = A.ensemble_stats([1.0, 2.0, 3.0, 4.0, 60.0], args[1], err_dof=9)
    check_true("ensemble, err_dof: p at the floor of the draws is 1/(draws+1) and the method calls it an upper bound",
               far["chi2_p"] == 1.0 / (A.CHI2_DRAWS + 1) and "upper bound (p < 5e-05)" in far.get("chi2_p_method", ""),
               f"p {far['chi2_p']}, method {far.get('chi2_p_method', '')}")
    wv, we = np.array(args[0]), np.array(args[1])
    wm = float((wv / we ** 2).sum() / (1 / we ** 2).sum())
    check_ratio("ensemble, err_dof: chi2_red is the same statistic", a["chi2_red"], float((((wv - wm) / we) ** 2).sum()) / 4, 1e-9)
    p_exact = A.ensemble_stats(*args)["chi2_p"]
    check("ensemble, err_dof: p is larger than with the errors taken as exact", a["chi2_p"] / p_exact, 1.5, 20.0, ">1")
    m = A.ensemble_stats(*args, err_dof=[9, None, 9, None, 9])
    check_true("ensemble, err_dof: runs without err_dof are taken as exact, and the method says so",
               "9 degrees of freedom" in m.get("chi2_p_method", "") and "runs without err_dof taken as exact" in m.get("chi2_p_method", ""))
    check("ensemble, err_dof: p between all-exact and all-estimated", float(p_exact < m["chi2_p"] < A.ensemble_stats(*args, err_dof=9)["chi2_p"]), 1, 1, "1")
    n9 = A.ensemble_stats(*args, err_dof=[None] * 5)
    check_true("ensemble, err_dof all None: the exact chi-square", n9["chi2_p"] == p_exact and "bootstrap" not in n9["chi2_p_method"])
    big = A.ensemble_stats(*args, err_dof=200)["chi2_p"]
    check("ensemble, err_dof 200: p approaches the exact chi-square (ratio)", big / p_exact, 0.85, 1.25, "1.05")
    for bad, what in (([9, 9], "wrong length"), (0, "zero"), (2.5, "not an integer"), (-3, "negative")):
        check(f"ensemble, err_dof {what}: refused", raises(ValueError, A.ensemble_stats, *args, err_dof=bad), 1, 1, "1")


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
        check_true("result file: a plain dict as meta is written as given", r["meta"] == {"engine": "lammps"})
        check_true("result file: valid true, err_dof null when not given", r.get("valid") is True and r.get("err_dof", 0) is None)
        check_true("result file: the reason of the status is stored", r["convergence"].get("reason") == conv.get("reason", "?"))
        (Path(d) / "bad.json").write_text('{"schema": "other"}')
        try:
            A.read_result(Path(d) / "bad.json")
            bad = 0.0
        except ValueError:
            bad = 1.0
        check("result file: wrong schema rejected", bad, 1, 1, "1")


def _write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def test_result_valid_and_errors():
    """err_dof and valid in the file; a value that is not a number; files that are not results."""
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        p = A.write_result("P1", "DENSITY", 1.05, "g/cm3", err=0.01, meta={}, directory=d, **_kw("err_dof", 9))
        raw = json.loads(p.read_text())
        check_true("result file: err_dof stored at the top level", raw.get("err_dof") == 9 and A.read_result(p).get("err_dof") == 9)
        check_true("result file: valid true for a finite value", raw.get("valid") is True)
        for bad, what in ((float("nan"), "NaN"), (float("inf"), "inf"), (None, "None")):
            p = A.write_result("P1", "BAD", bad, "GPa", meta={}, directory=d)
            text = p.read_text()
            raw = json.loads(text)
            check_true(f"result file: value {what} -> null, valid false, strict JSON", raw["value"] is None and raw.get("valid") is False and "NaN" not in text and "Infinity" not in text)
            r = A.read_result(p)
            check_true(f"result file: value {what} reads back as not valid", r["value"] is None and r.get("valid") is False)
        # files written before 'valid' and 'err_dof' existed
        old = {"schema": "adept2-result-1", "pid": "P0", "property": "DENSITY", "value": 1.01, "units": "g/cm3", "err_single": 0.004,
               "err_method": "standard error of 10 block means", "err_reliable": True, "converged": "converged",
               "convergence": {"status": "converged"}, "method": "", "details": {}, "meta": {"engine": "lammps"}}
        r = A.read_result(_write(d / "old.result.json", json.dumps(old)))
        check_true("result file: older file (no valid, no err_dof) is read: valid true, err_dof None", r["value"] == 1.01 and r.get("valid") is True and r.get("err_dof", 0) is None)
        r = A.read_result(_write(d / "old2.result.json", json.dumps(dict(old, value=None))))
        check_true("result file: older file with value null: valid false", r.get("valid") is False)
        r = A.read_result(_write(d / "min.result.json", '{"schema": "adept2-result-1", "pid": "P0", "property": "X", "value": 2}'))
        check_true("result file: only schema, pid, property and value are required", r["value"] == 2 and r["valid"] is True)
        # anything else: one ValueError with a one-line message that names the file
        cases = (("not JSON", "this is not json"), ("empty file", ""), ("a list", "[]"), ("null", "null"), ("a number", "3.5"),
                 ("pid missing", '{"schema": "adept2-result-1", "property": "X", "value": 1.0}'),
                 ("property missing", '{"schema": "adept2-result-1", "pid": "P", "value": 1.0}'),
                 ("value missing", '{"schema": "adept2-result-1", "pid": "P", "property": "X"}'),
                 ("value a string", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": "1.0"}'),
                 ("value true", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": true}'),
                 ("value NaN token", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": NaN}'),
                 ("pid a number", '{"schema": "adept2-result-1", "pid": 12, "property": "X", "value": 1.0}'),
                 ("pid empty", '{"schema": "adept2-result-1", "pid": "", "property": "X", "value": 1.0}'),
                 ("err_single a string", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": 1.0, "err_single": "0.1"}'),
                 ("err_dof 0", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": 1.0, "err_dof": 0}'),
                 ("err_dof 2.5", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": 1.0, "err_dof": 2.5}'),
                 ("meta a list", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": 1.0, "meta": []}'),
                 ("valid a string", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": 1.0, "valid": "yes"}'),
                 ("units a number", '{"schema": "adept2-result-1", "pid": "P", "property": "X", "value": 1.0, "units": 3}'),
                 ("schema a list", '{"schema": ["adept2-result-1"], "pid": "P", "property": "X", "value": 1.0}'))
        for what, text in cases:
            f = _write(d / "odd.result.json", text)
            try:
                A.read_result(f)
                got = "no error"
            except ValueError as e:
                got = "ok" if ("\n" not in str(e) and "odd.result.json" in str(e)) else "message"
            except Exception as e:                  # KeyError, TypeError, AttributeError: what the collector does not catch
                got = type(e).__name__
            check(f"read_result: {what} -> ValueError naming the file" + ("" if got == "ok" else f" [{got}]"), float(got == "ok"), 1, 1, "1")
        try:
            A.read_result(d / "no_such_file.result.json")
            got = 0.0
        except OSError:
            got = 1.0
        check("read_result: a missing file -> OSError", got, 1, 1, "1")


def _kw(name, value):
    """Keyword argument that an older write_result does not know (the check then fails, not the run)."""
    import inspect
    return {name: value} if name in inspect.signature(A.write_result).parameters else {}


def _run_meta(pid=None, directory=None):
    """run_meta with the PID when the module supports it."""
    import inspect
    if "pid" in inspect.signature(A.run_meta).parameters:
        return A.run_meta(pid, directory)
    return A.run_meta()


def test_result_meta():
    """Run labels: taken only from the run record of the PID being written, found on disk when the
    environment does not name it, and said to be missing when they are."""
    saved = {k: os.environ.get(k) for k in ("ADEPT_RUN_META", "ADEPT_ENGINE", "ADEPT_FORCE_FIELD", "CHARGE_METHOD",
                                            "ADEPT_REPLICA", "ADEPT_SEED", "ADEPT_BASE_PID", "ADEPT_CODE_COMMIT")}
    for k in saved:
        os.environ.pop(k, None)
    try:
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "POLYMER_DATA"

            def record(pid, engine, **extra):
                rec = dict({"pid": pid, "engine": engine, "force_field": "GAFF2", "charge_method": "RESP", "replica": "r2",
                            "seed": "20001", "base_pid": "P", "code_commit": "abc1234"}, **extra)
                return _write(root / "RESULTS" / f"run_meta.{rec.get('pid', pid)}.json", json.dumps(rec))

            def builder(pid, where, **extra):
                rec = dict({"pid": pid, "force_field_used": "GAFF2", "seed_applied": "20001", "charge_method_applied": "RESP"}, **extra)
                return _write(where / f"{pid}_builder_meta.json", json.dumps(rec))

            def write(pid, meta="lookup", env=None):
                """Write one result file for pid in its STRUCTURE folder; returns (meta in the file, stderr text)."""
                if env is None:
                    os.environ.pop("ADEPT_RUN_META", None)
                else:
                    os.environ["ADEPT_RUN_META"] = str(env)
                out = root / "STRUCTURE" / pid
                out.mkdir(parents=True, exist_ok=True)
                err = io.StringIO()
                with contextlib.redirect_stderr(err):
                    m = A.run_meta() if meta == "legacy" else None
                    p = A.write_result(pid, "DENSITY", 1.0, "g/cm3", err=0.01, meta=m, directory=out)
                return json.loads(p.read_text())["meta"], err.getvalue()

            rec_a = record("PA__r2", "lammps")
            rec_b = record("PB__r1", "openmm", force_field="DREIDING", replica="r1", seed="777")
            builder("PA__r2", root / "MODEL" / "PA__r2")
            builder("PB__r1", root / "MODEL" / "PB__r1", force_field_used="DREIDING", charge_method_applied="Gasteiger")

            check_true("meta: BUILDER_KEYS has charge_method_applied", "charge_method_applied" in A.BUILDER_KEYS)
            # the environment names the record of this PID
            m, err = write("PA__r2", env=rec_a)
            check_true("meta, record named by the environment: labels copied", m.get("engine") == "lammps" and m.get("replica") == "r2" and m.get("seed") == "20001")
            check_true("meta, record named by the environment: meta_source 'env', no warning", m.get("meta_source") == "env" and err == "")
            check_true("meta: builder record copied, with charge_method_applied", m.get("force_field_used") == "GAFF2" and m.get("seed_applied") == "20001"
                       and m.get("charge_method_applied") == "RESP")
            # nothing in the environment: the record is found next to the structure folder
            m, err = write("PA__r2")
            check_true("meta, no environment: run record found on disk, labels copied", m.get("engine") == "lammps" and m.get("force_field") == "GAFF2" and m.get("code_commit") == "abc1234")
            check_true("meta, no environment: meta_source 'found', no warning", m.get("meta_source") == "found" and err == "")
            check_true("meta, no environment: builder record found too", m.get("force_field_used") == "GAFF2" and m.get("charge_method_applied") == "RESP")
            # the environment names another run (a shell left over from PB__r1): its labels must not be copied
            for how in ("lookup", "legacy"):
                m, err = write("PA__r2", meta=how, env=rec_b)
                tag = "meta left out" if how == "lookup" else "meta=run_meta()"
                check_true(f"meta, environment names another PID ({tag}): this PID's labels", m.get("engine") == "lammps" and m.get("force_field") == "GAFF2"
                           and m.get("replica") == "r2" and m.get("seed") == "20001")
                check_true(f"meta, environment names another PID ({tag}): this PID's builder record", m.get("force_field_used") == "GAFF2" and m.get("charge_method_applied") == "RESP")
                check_true(f"meta, environment names another PID ({tag}): meta_source 'found'", m.get("meta_source") == "found")
            # no record for this PID anywhere: empty labels, said so in the file and on stderr
            os.environ["ADEPT_ENGINE"] = "lammps"
            m, err = write("PC__r1", env=rec_b)
            os.environ.pop("ADEPT_ENGINE")
            check_true("meta, no record for this PID: every label empty", all(m.get(k, "?") == "" for k in A.META_KEYS + tuple(A.BUILDER_KEYS)))
            check_true("meta, no record for this PID: meta_source 'none'", m.get("meta_source") == "none")
            check_true("meta, no record for this PID: one WARNING line on stderr naming the file", err.count("\n") == 1 and "WARNING" in err and "PC__r1_DENSITY.result.json" in err)
            # PIDs are compared as text: 0012 and 12 are different runs
            rec_12 = record("12", "lammps")
            m, err = write("0012", env=rec_12)
            check_true("meta: the record of PID 12 is not used for PID 0012", m.get("engine", "?") == "" and m.get("meta_source") == "none")
            m, _ = write("12")
            check_true("meta: and it is used for PID 12", m.get("engine") == "lammps" and m.get("meta_source") == "found")
            # a record under the right file name that names another PID inside is not used
            _write(root / "RESULTS" / "run_meta.PD.json", json.dumps({"pid": "PX", "engine": "openmm"}))
            m, _ = write("PD")
            check_true("meta: a run record whose 'pid' differs from its file name is not used", m.get("engine", "?") == "" and m.get("meta_source") == "none")
            # a hand-made record without a "pid" key names no other run and is used
            _write(root / "RESULTS" / "run_meta.PJ.json", json.dumps({"engine": "openmm", "replica": "r9"}))
            m, _ = write("PJ")
            check_true("meta: a run record without a 'pid' key is used as given", m.get("engine") == "openmm" and m.get("meta_source") == "found")
            # builder record: in the result folder itself; of another PID; missing; unreadable
            record("PE", "lammps")
            builder("PE", root / "STRUCTURE" / "PE", seed_applied="4242", charge_method_applied="AM1-BCC")
            m, _ = write("PE")
            check_true("meta: builder record in the result folder is found", m.get("seed_applied") == "4242" and m.get("charge_method_applied") == "AM1-BCC")
            record("PF", "lammps")
            _write(root / "MODEL" / "PF" / "PF_builder_meta.json", json.dumps({"pid": "PA__r2", "force_field_used": "GAFF2", "seed_applied": "1"}))
            m, _ = write("PF")
            check_true("meta: a builder record that names another PID is not used", m.get("force_field_used", "?") == "" and m.get("seed_applied", "?") == "")
            record("PG", "lammps")
            _write(root / "MODEL" / "PG" / "PG_builder_meta.json", json.dumps({"pid": "PG", "force_field_used": "GAFF2", "seed_applied": "5"}))
            m, _ = write("PG")
            check_true("meta: builder record without charge_method_applied (older builder) -> empty string", m.get("force_field_used") == "GAFF2" and m.get("charge_method_applied", "?") == "")
            record("PH", "lammps")
            _write(root / "MODEL" / "PH" / "PH_builder_meta.json", "{ not json")
            m, _ = write("PH")
            check_true("meta: unreadable builder record -> empty strings, run labels kept", m.get("engine") == "lammps" and m.get("force_field_used", "?") == "")
            _write(root / "RESULTS" / "run_meta.PI.json", "[1, 2]")
            m, _ = write("PI")
            check_true("meta: a run record that is not a JSON object is not used", m.get("meta_source") == "none")
            # run_meta called directly
            os.environ["ADEPT_RUN_META"] = str(rec_b)
            m = _run_meta("PA__r2", root / "STRUCTURE" / "PA__r2")
            check_true("run_meta(pid, directory): record of this PID, not the one in the environment", m.get("engine") == "lammps" and m.get("meta_source") == "found")
            m = A.run_meta()
            check_true("run_meta(): older call without a PID still returns the record in the environment", m.get("engine") == "openmm" and m.get("force_field_used") == "DREIDING")
            os.environ.pop("ADEPT_RUN_META")
            os.environ["ADEPT_ENGINE"] = "lammps"
            m = A.run_meta()
            check_true("run_meta(): without a record, the ADEPT_* variables (older behavior)", m.get("engine") == "lammps" and m.get("force_field_used", "?") == "")
            os.environ.pop("ADEPT_ENGINE")
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


if __name__ == "__main__":
    for fn in (test_acf_and_g, test_series_error_coverage, test_series_pins, test_reliability_criteria, test_function_stats,
               test_blocking, test_trend, test_trend_slow_modes, test_equilibration, test_ensemble, test_result_file,
               test_result_valid_and_errors, test_result_meta):
        print(f"\n== {fn.__name__}")
        try:
            fn()
        except Exception as exc:                    # a crash is a failed check, and the other groups still run
            FAILS.append(f"{fn.__name__} stopped: {type(exc).__name__}: {exc}")
            print(f"FAIL  {fn.__name__} stopped: {type(exc).__name__}: {exc}")
    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)
