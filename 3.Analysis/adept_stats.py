#!/usr/bin/env python3
"""ADEPT2 common statistics: single-run error bars, convergence checks, ensemble statistics and
the result-file format shared by every property.

Every property is reported with the same four things:

  1. value and single-run error bar   series_stats() for a time average,
                                      function_stats() for anything computed from a record
                                      (a variance, a fitted slope, a fluctuation formula)
  2. convergence                      trend_test() and convergence_curve()
  3. ensemble error bar               ensemble_stats() over independently built systems
  4. a result file                    write_result() -> <PID>_<PROPERTY>.result.json

Single-run error of a time average. Successive MD samples are correlated, so the naive
std/sqrt(N) is too small. The record is cut into 10 equal blocks and the error is the standard
error of the 10 block means (9 degrees of freedom: +-1 err covers 66%, +-2.26 err covers 95%).
The usual alternative, std*sqrt(g/N) with the statistical inefficiency g summed from the
autocorrelation function up to a self-consistent window, is computed as err_acf but is not used:
when the series has a weak slow mode on top of fast fluctuations, which is the normal case for a
glass, the window closes after the fast decay and the error comes out about three times too small
(see tests). Block means include the slow mode as long as it is shorter than a block.

The error is marked unreliable (err_reliable false) when any of these holds: fewer than 50
independent samples by the autocorrelation count; neighboring block means (40 blocks) correlated
by more than 0.3, the sign of a mode slower than the blocks; a significant linear trend through
the block means. A mode slower than the whole record cannot always be seen from one run; that is
what the ensemble error bar is for.

Single-run error of a derived quantity. The record is cut into n_blocks equal blocks and the
delete-one-block jackknife gives the error of func(whole record). The blocks must be much longer
than the correlation time of the data. The flag uses the same three criteria; the number of
independent samples is counted in every column of the record and in its squared deviations.

Convergence. The record is cut into blocks, the property is computed in each block, and a
straight line is fitted through the block values. "drift" is the fitted change from the first
block to the last. Its uncertainty allows for correlation between neighboring blocks: the lag-1
correlation of the scatter around the line is measured (on four times finer blocks when the
record is available) and the uncertainty is enlarged by the factor an AR(1) process with that
correlation requires. The status is
    drifting      the drift is statistically significant and larger than the tolerance
    converged     the drift and its 95% uncertainty both fit inside the tolerance
    undetermined  neither; the returned "reason" says why
When that correlation is above 0.4 the record holds a mode as slow as the blocks or slower and the
long-run uncertainty of the drift cannot be estimated from it, only bounded. Then "converged" is
issued only when the drift fits inside the tolerance with the uncertainty enlarged by the largest
factor the test ever uses (correlation 0.95; 2.8 times for 10 blocks), and "drifting" only when
the fitted change with its plain least-squares 95% interval lies wholly outside a nonzero
tolerance: a change that large inside the record means the value has not settled, whatever its
cause. So for such a record "drifting" can also be a slow fluctuation: on stationary series with
block correlation 0.5 to 0.8 and scatter above the tolerance it is issued for 15 to 35% of the
records (slow_mode true marks these cases). A mode slower than the record that happens to look
like a straight line cannot be told from a drift.
The tolerance is a fraction of the value (default 1%) and is set per property.

Ensemble. For n independent runs: mean, sample standard deviation, standard error, and the 95%
confidence half-width from Student's t. When single-run errors are given, chi-square about the
inverse-variance weighted mean tests whether the scatter between runs is explained by them. The
single-run errors are themselves estimates from a few blocks; when their degrees of freedom are
given (err_dof) the p value allows for that, otherwise they are taken as exact and the output
says so. In a glass the scatter usually is not explained: each built sample is frozen in a
different structure, so the between-sample scatter is the larger and the right error bar for the
material.

All functions are checked against series with known answers in tests/test_adept_stats.py.
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy import stats as _st

SCHEMA = "adept2-result-1"
MIN_NEFF = 50          # fewer independent samples than this: single-run error marked unreliable
ERR_BLOCKS = 10        # blocks behind every single-run error bar
R1_BLOCKS = 40         # blocks for the slow-mode check
R1_LIMIT = 0.3         # neighboring block means correlated more than this: error marked unreliable
ACF_WINDOW_C = 5.0     # autocorrelation sum stops at the first lag M >= ACF_WINDOW_C * tau
BLOCKING_RISE_TOL = 0.1   # blocking plateau: block means at that level correlated less than this (upper 95% bound)
EQUIL_Z = 5.0          # detect_equilibration: dropped and kept part must differ by this many standard errors
TREND_FINE = 4         # convergence: finer blocks per block, used to measure the block correlation
TREND_R1_LIMIT = 0.4   # convergence: correlation above this means a slow mode the record does not resolve
TREND_R1_MAX = 0.95    # convergence: largest correlation used in the uncertainty factor
CHI2_DRAWS = 20000     # ensemble: draws behind the p value when the single-run errors are estimates
CHI2_SEED = 20261206   # ensemble: fixed seed of those draws, so the p value is the same on every call


# ----------------------------------------------------------------------------- time averages
def acf(x):
    """Normalized autocorrelation function rho(k), k = 0..N-1 (FFT, biased 1/N normalization)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    d = x - x.mean()
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(d, nfft)
    c = np.fft.irfft(f * np.conj(f), nfft)[:n] / n
    if c[0] <= 0:
        return np.ones(1)
    return c / c[0]


def statistical_inefficiency(x, c=ACF_WINDOW_C):
    """g = 1 + 2 sum rho(k) with a self-consistent window. Returns (g, window, hit_end).

    hit_end is True when no window M >= c*tau exists inside the first half of the record, i.e.
    the correlation time is not resolved; g is then a lower bound.
    """
    rho = acf(x)
    n = rho.size
    if n < 4:
        return 1.0, 0, True
    half = n // 2
    tau = 0.5 + np.cumsum(rho[1:half])            # tau(M) for M = 1..half-1
    m = np.arange(1, half)
    ok = np.nonzero(m >= c * tau)[0]
    if ok.size == 0:
        return float(max(1.0, 2.0 * tau.max())), int(half - 1), True
    i = ok[0]
    return float(max(1.0, 2.0 * tau[i])), int(m[i]), False


def _lag1(v):
    """Lag-1 autocorrelation of the values v about their mean (0 for constant v)."""
    d = np.asarray(v, dtype=float)
    d = d - d.mean()
    den = float((d * d).sum())
    return float((d[1:] * d[:-1]).sum() / den) if den > 0 else 0.0


def _blocking_levels(x, min_blocks):
    """Rows of blocking_curve plus a fifth column: lag-1 correlation of the block means at that level."""
    x = np.asarray(x, dtype=float)
    rows, size = [], 1
    while x.size >= min_blocks:
        nb = x.size
        sem = x.std(ddof=1) / math.sqrt(nb)
        rows.append((size, nb, sem, sem / math.sqrt(2.0 * (nb - 1)), _lag1(x)))
        x = 0.5 * (x[0:2 * (nb // 2):2] + x[1:2 * (nb // 2):2])
        size *= 2
    return np.array(rows).reshape(-1, 5)


def blocking_curve(x, min_blocks=16):
    """Flyvbjerg-Petersen blocking. Rows: block size, number of blocks, sem, uncertainty of sem."""
    return _blocking_levels(x, min_blocks)[:, :4]


def blocking_sem(x, min_blocks=16):
    """Plateau of the blocking curve. Returns (sem, block_size, plateau_found).

    The sem rises from one level to the next by the factor sqrt(1 + r), r being the lag-1
    correlation of the block means, so the curve is flat only where r is close to zero. A level is
    accepted as the plateau when (a) the upper 95% bound of its r, max(r, 0) + 1.645/sqrt(blocks),
    is at most BLOCKING_RISE_TOL, and (b) no later level lies above it by more than twice the
    sum of the two uncertainties (a later significant rise is the sign of a slower mode). A rule
    of type (b) alone, used before, accepts a level as soon as the later, noisier levels cannot
    contradict it, which is well before the curve is flat (sem 17% low at 100 independent
    samples). Rule (a) needs at least 271 blocks, so a plateau is reported only
    when the record holds a few thousand correlation times; then the value is typically within
    5% of the true standard error (the bound is a 95% one: about one time in twenty the reported
    plateau is up to 10% low). Without a plateau the largest value is returned. It is usually a
    lower bound, but it is the largest of several noisy values and can also come out too high.
    """
    cur = _blocking_levels(x, min_blocks)
    if cur.shape[0] == 0:
        return float("nan"), 0, False
    for i in range(cur.shape[0] - 1):
        flat = max(cur[i, 4], 0.0) + 1.645 / math.sqrt(cur[i, 1]) <= BLOCKING_RISE_TOL
        if flat and np.all(cur[i + 1:, 2] - cur[i, 2] <= 2.0 * (cur[i + 1:, 3] + cur[i, 3])):
            return float(cur[i, 2]), int(cur[i, 0]), True
    j = int(np.argmax(cur[:, 2]))
    return float(cur[j, 2]), int(cur[j, 0]), False


def block_r1(x, n_blocks=R1_BLOCKS):
    """Lag-1 correlation between neighboring block means. Near 0 when the blocks are independent;
    clearly positive when a mode slower than the blocks is present."""
    return _lag1([b.mean() for b in np.array_split(np.asarray(x, dtype=float), n_blocks)])


def series_stats(x, dt=1.0, n_blocks=ERR_BLOCKS):
    """Mean of a correlated series with its standard error.

    err is the standard error of n_blocks block means (n_blocks - 1 degrees of freedom).
    dt is the time between samples (any unit; tau_acf is returned in the same unit).
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    if n < 4 * R1_BLOCKS:
        raise ValueError(f"series_stats needs at least {4 * R1_BLOCKS} samples")
    g, window, hit_end = statistical_inefficiency(x)
    sd = float(x.std(ddof=1))
    bm = np.array([b.mean() for b in np.array_split(x, n_blocks)])
    err = float(bm.std(ddof=1) / math.sqrt(n_blocks))
    b_sem, b_size, b_ok = blocking_sem(x)
    r1 = block_r1(x)
    p_trend = float(_st.linregress(np.arange(n_blocks), bm).pvalue)
    reliable = (not hit_end) and n / g >= MIN_NEFF and r1 <= R1_LIMIT and p_trend >= 0.05
    return {
        "value": float(x.mean()),
        "err": err,
        "err_method": f"standard error of {n_blocks} block means",
        "err_dof": int(n_blocks - 1),
        "std": sd,
        "n_samples": int(n),
        "g_acf": g,
        "tau_acf": 0.5 * g * dt,
        "n_eff_acf": n / g,
        "n_eff": float(sd * sd / (err * err)) if err > 0 else float("inf"),
        "err_acf": sd * math.sqrt(g / n),
        "err_blocking": b_sem,
        "blocking_plateau": bool(b_ok),
        "block_r1": r1,
        "trend_p": p_trend,
        "err_reliable": bool(reliable),
    }


def detect_equilibration(x, n_grid=40):
    """Start index that maximizes the number of independent samples in x[t0:] (Chodera, 2016),
    accepted only when the dropped part really differs from the rest.

    Returns (t0, g, n_eff). Only the first 3/4 of the record is searched.

    On a stationary record the maximum is a selection effect: some start always makes the rest
    look less correlated than it is, and the error bar of that stretch comes out too small (30%
    too small at 25 independent samples). So a start later than 0 is accepted only when the mean
    of the dropped part differs from the mean of the kept part by more than EQUIL_Z standard
    errors. The standard error comes from the variance and the statistical inefficiency of the
    kept part; the high threshold allows for the start having been picked because the two parts
    differ. Otherwise 0 is returned with g and n_eff of the whole record.

    Limits: a transient smaller than about two standard deviations of the data is mostly left
    in (a fixed skip handles that better). On stationary records with very few independent
    samples a start is still accepted now and then (1 to 2% of records at 25 independent
    samples, 7% at 10), because the standard error itself is poorly known there; the error bar
    of such records is marked unreliable in any case.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    g0, _, _ = statistical_inefficiency(x)
    whole = (0, g0, n / g0)
    best = whole
    for t0 in np.unique(np.linspace(0, int(0.75 * n), n_grid).astype(int)):
        g, _, _ = statistical_inefficiency(x[t0:])
        n_eff = (n - t0) / g
        if n_eff > best[2]:
            best = (int(t0), g, n_eff)
    t0 = best[0]
    if t0 > 0:
        tail = x[t0:]
        var_mean = float(tail.var(ddof=1)) * best[1] / tail.size      # variance of the kept part's mean
        se = math.sqrt(var_mean * (1.0 + tail.size / t0))             # of the difference of the two means
        if not (se > 0 and abs(float(x[:t0].mean() - tail.mean())) > EQUIL_Z * se):
            return whole
    return best


# ----------------------------------------------------------------------- derived quantities
def _blocks(data, n_blocks):
    data = np.asarray(data, dtype=float)
    if data.shape[0] < 2 * n_blocks:
        raise ValueError(f"record of {data.shape[0]} rows is too short for {n_blocks} blocks")
    return np.array_split(data, n_blocks)


def record_n_eff(data):
    """Smallest number of independent samples among the columns of a record.

    A derived quantity has no single series to take a correlation time from, so every column of
    the record and the squared deviation of every column from its mean (the series behind a
    variance or a fluctuation formula) is treated as a series: N / g by statistical_inefficiency,
    and the smallest is returned. Constant columns are skipped. Returns (n_eff, resolved);
    resolved is False when some correlation time is not resolved by the record (n_eff is then an
    upper bound) or when no column fluctuates.
    """
    data = np.asarray(data, dtype=float)
    n = data.shape[0]
    n_eff, resolved, seen = float("inf"), True, False
    for col in data.reshape(n, -1).T:
        for series in (col, (col - col.mean()) ** 2):
            if not np.all(np.isfinite(series)) or np.ptp(series) == 0:
                continue
            g, _, hit_end = statistical_inefficiency(series)
            n_eff, resolved, seen = min(n_eff, n / g), resolved and not hit_end, True
    return (n_eff, resolved) if seen else (0.0, False)


def function_reliability(data, func, n_blocks=ERR_BLOCKS, r1_blocks=R1_BLOCKS):
    """Reliability of a block-based error bar on func(data), the counterpart of the flag in
    series_stats for a derived quantity. The error is marked unreliable when any of these holds:

      fewer than MIN_NEFF independent samples in some column of the record or in its squared
      deviations (record_n_eff; data should hold only the columns func uses);
      func on r1_blocks consecutive blocks gives neighboring values correlated by more than
      R1_LIMIT;
      the n_blocks block values show a significant straight-line trend (p < 0.05).

    Records shorter than 4 * r1_blocks samples are marked unreliable.
    """
    data = np.asarray(data, dtype=float)
    bad = {"block_r1": None, "trend_p": None, "n_eff_min": None, "err_reliable": False}
    if data.shape[0] < 4 * r1_blocks:
        return bad
    v = np.array([float(func(b)) for b in _blocks(data, r1_blocks)])
    if not np.all(np.isfinite(v)):
        return bad
    r1 = _lag1(v)
    bv = np.array([float(func(b)) for b in _blocks(data, n_blocks)])
    p_trend = float(_st.linregress(np.arange(n_blocks), bv).pvalue) if np.ptp(bv) > 0 else 1.0
    n_eff, resolved = record_n_eff(data)
    reliable = resolved and n_eff >= MIN_NEFF and r1 <= R1_LIMIT and p_trend >= 0.05
    return {"block_r1": r1, "trend_p": p_trend, "n_eff_min": float(n_eff), "err_reliable": bool(reliable)}


def function_stats(data, func, n_blocks=10):
    """func(data) with a delete-one-block jackknife error.

    data: array whose first axis is time. func: maps such an array to a number.
    Returns value, err (n_blocks - 1 degrees of freedom), the per-block values, the jackknife
    bias estimate and the reliability flag of function_reliability.
    """
    data = np.asarray(data, dtype=float)
    blocks = _blocks(data, n_blocks)
    full = float(func(data))
    loo = np.array([float(func(np.concatenate(blocks[:i] + blocks[i + 1:]))) for i in range(n_blocks)])
    err = math.sqrt((n_blocks - 1) / n_blocks * float(((loo - loo.mean()) ** 2).sum()))
    out = {
        "value": full,
        "err": err,
        "err_method": f"jackknife over {n_blocks} blocks",
        "err_dof": int(n_blocks - 1),
        "n_blocks": int(n_blocks),
        "block_values": [float(func(b)) for b in blocks],
        "jackknife_bias": float((n_blocks - 1) * (loo.mean() - full)),
        "n_samples": int(data.shape[0]),
    }
    out.update(function_reliability(data, func, n_blocks))
    return out


# ------------------------------------------------------------------------------ convergence
def _line_residuals(v):
    """Residuals of the least-squares straight line through equally spaced values."""
    v = np.asarray(v, dtype=float)
    t = np.arange(v.size, dtype=float) - (v.size - 1) / 2.0
    d = v - v.mean()
    return d - float((d * t).sum() / (t * t).sum()) * t


def _trend_inflation(phi, n, k=1):
    """Factor by which correlation enlarges the standard error of the least-squares slope through
    n block values, compared with the usual formula for independent values.

    Each block value is the mean of k finer values, and the finer values scatter around the line
    as an AR(1) process with lag-1 correlation phi. The factor is exact for that model: the true
    variance of the slope over the variance the usual formula expects (which is itself lowered by
    the correlation of the residuals). 1 for phi <= 0.
    """
    if phi <= 0:
        return 1.0
    m = n * k
    if m > 2000:                      # long-record limit of the same model, to keep the matrices small
        j = np.arange(1, k)
        within = 1.0 + 2.0 * float(((1.0 - j / k) * phi ** j).sum())     # variance of a block mean / (variance / k)
        return math.sqrt((1.0 + phi) / (1.0 - phi) / within)
    i = np.arange(m)
    cov_fine = phi ** np.abs(i[:, None] - i[None, :])
    avg = np.kron(np.eye(n), np.full((1, k), 1.0 / k))
    cov = avg @ cov_fine @ avg.T                         # covariance of the n block values (any scale)
    t = np.arange(n, dtype=float) - (n - 1) / 2.0
    w = t / float((t * t).sum())                         # weights of the slope
    x = np.column_stack([np.ones(n), t])
    resid = np.eye(n) - x @ np.linalg.solve(x.T @ x, x.T)
    true_var = float(w @ cov @ w)
    assumed_var = float(np.trace(resid @ cov)) / (n - 2) * float(w @ w)
    return math.sqrt(true_var / assumed_var)


def trend_test(block_values, value=None, tol=0.01, alpha=0.05, fine_values=None):
    """Straight-line trend through equally spaced block values.

    drift is the fitted change from the first block to the last; tol is a fraction of |value|
    (the mean of the block values when value is not given). See the module docstring for status.

    fine_values (optional): the same quantity on k times finer consecutive blocks (k = 2 or more,
    k * len(block_values) values in all). They are used only to measure how strongly neighboring
    values are correlated around the fitted line. Without them the block values themselves are
    used, which corrects only part of the effect because so few values give a noisy correlation.

    drift_err includes the correlation factor (see _trend_inflation); drift_err_independent is the
    plain least-squares value. slow_mode is True when the measured correlation is above
    TREND_R1_LIMIT; corr_factor_max is the factor for the largest correlation used (TREND_R1_MAX),
    which a slow-mode record must pass to be called converged. reason says why the status is "undetermined" (empty otherwise, except for a
    record of identical values).
    """
    y = np.asarray(block_values, dtype=float)
    n = y.size
    if n < 4:
        raise ValueError("trend_test needs at least 4 blocks")
    finite = bool(np.all(np.isfinite(y)))
    ref = abs(float(np.mean(y)) if value is None else float(value)) if finite else float("nan")
    out = {
        "status": "undetermined",
        "drift": float("nan"),
        "drift_err": float("nan"),
        "drift_rel": float("nan"),
        "drift_resolution_rel": float("nan"),
        "p_value": float("nan"),
        "tol_rel": float(tol),
        "n_blocks": int(n),
        "drift_err_independent": float("nan"),
        "block_corr": None,
        "block_corr_values": 0,
        "corr_factor": None,
        "corr_factor_max": None,
        "slow_mode": False,
        "reason": "",
    }
    if not finite or not math.isfinite(ref):
        out["reason"] = "a block value or the reference value is not a finite number"
        return out
    limit = tol * ref
    if np.ptp(y) == 0:
        # identical block values: the drift is exactly zero and there is no scatter to take an
        # uncertainty from (scipy's linregress returns NaN here, and the answer must not depend on that)
        out.update(status="converged", drift=0.0, drift_err=0.0, drift_err_independent=0.0, p_value=1.0,
                   drift_rel=0.0 if ref > 0 else float("nan"), drift_resolution_rel=0.0 if ref > 0 else float("nan"),
                   reason="all block values are equal: zero drift, no scatter to estimate an uncertainty from")
        return out
    fit = _st.linregress(np.arange(n, dtype=float), y)
    span = n - 1
    drift, err_ols = fit.slope * span, fit.stderr * span

    # correlation of the scatter around the line, from the finer values when they are usable
    src, k = y, 1
    if fine_values is not None:
        f = np.asarray(fine_values, dtype=float)
        if f.ndim == 1 and f.size >= 2 * n and f.size % n == 0 and np.all(np.isfinite(f)) and np.ptp(f) > 0:
            src, k = f, f.size // n
    res = _line_residuals(src)
    scale = float(np.max(np.abs(src)))
    rss = float((res * res).sum())
    # residuals at rounding level (a noise-free line) carry no information on correlation
    r = float((res[1:] * res[:-1]).sum() / rss) if rss > src.size * (1e-12 * scale) ** 2 else 0.0
    m = src.size
    # The lag-1 correlation of residuals is biased low by (2 + 4 rho) / m. With the finer values
    # (m >= 2 n) the bias is removed; with the few block values alone the correction would be
    # larger than the quantity and would mostly add noise, so the raw value is used.
    phi = (r + 2.0 / m) / (1.0 - 4.0 / m) if k > 1 else r
    phi = min(max(phi, 0.0), TREND_R1_MAX)
    factor = _trend_inflation(phi, n, k)
    factor_max = _trend_inflation(TREND_R1_MAX, n, k)
    drift_err = err_ols * factor
    slow = r > TREND_R1_LIMIT

    tcrit = float(_st.t.ppf(1.0 - alpha / 2.0, n - 2))
    significant = abs(drift) > tcrit * drift_err
    if factor == 1.0:
        p_value = float(fit.pvalue)
    elif drift_err > 0:
        p_value = float(2.0 * _st.t.sf(abs(drift) / drift_err, n - 2))
    else:
        p_value = 0.0
    reason = ""
    if slow:
        # A slow mode the record does not resolve: the long-run uncertainty of the drift is not
        # known. What is known is the change inside this record; the plain least-squares error
        # bounds its uncertainty (slow mode and curvature both enlarge the residuals). A change
        # whose whole plain interval lies outside a nonzero tolerance is reported as drifting.
        # The uncertainty is bounded, though: the factor for the largest correlation the test uses.
        # A drift that fits inside the tolerance even with that factor is converged.
        if limit > 0 and abs(drift) - tcrit * err_ols > limit:
            status = "drifting"
        elif abs(drift) + tcrit * err_ols * factor_max <= limit:
            status = "converged"
        else:
            status = "undetermined"
            reason = (f"neighboring block values are correlated (lag-1 correlation {r:.2f} over {m} values): "
                      "the record holds a mode as slow as its blocks or slower, so the uncertainty of the drift "
                      "cannot be estimated from it")
    elif significant and abs(drift) > limit:
        status = "drifting"
    elif abs(drift) + tcrit * drift_err <= limit:
        status = "converged"
    else:
        status = "undetermined"
        if abs(drift) > limit:
            reason = "the drift is larger than the tolerance but not statistically significant: the record is too noisy to tell"
        else:
            reason = ("the drift is inside the tolerance but its 95% interval reaches beyond it: the record is too "
                      "noisy to show a drift of the size of the tolerance")
    out.update(
        status=status,
        drift=float(drift),
        drift_err=float(drift_err),
        drift_rel=float(drift / ref) if ref > 0 else float("nan"),
        drift_resolution_rel=float(tcrit * drift_err / ref) if ref > 0 else float("nan"),
        p_value=p_value,
        drift_err_independent=float(err_ols),
        block_corr=r,
        block_corr_values=int(m),
        corr_factor=float(factor),
        corr_factor_max=float(factor_max),
        slow_mode=bool(slow),
        reason=reason,
    )
    return out


def convergence_curve(data, func, fractions=(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)):
    """func on the first fraction f of the record, for each f. Rows: [f, value]."""
    data = np.asarray(data, dtype=float)
    n = data.shape[0]
    return [[float(f), float(func(data[:max(2, int(round(f * n)))]))] for f in fractions]


def series_convergence(x, tol=0.01, n_blocks=10):
    """trend_test and convergence_curve for the mean of a series. The block correlation is
    measured on TREND_FINE times finer blocks when the series is long enough."""
    x = np.asarray(x, dtype=float)
    m = TREND_FINE * n_blocks
    fine = [b.mean() for b in np.array_split(x, m)] if x.size >= 2 * m else None
    out = trend_test([b.mean() for b in _blocks(x, n_blocks)], value=x.mean(), tol=tol, fine_values=fine)
    out["curve"] = convergence_curve(x, np.mean)
    return out


def function_convergence(data, func, value, block_values, tol=0.01):
    """trend_test and convergence_curve for a derived quantity (block_values from function_stats).
    The block correlation is measured from func on TREND_FINE times finer blocks when the record
    has at least 4 rows per finer block and func is finite on all of them."""
    data = np.asarray(data, dtype=float)
    m = TREND_FINE * len(block_values)
    fine = None
    if data.shape[0] >= 4 * m:
        fine = [float(func(b)) for b in np.array_split(data, m)]
    out = trend_test(block_values, value=value, tol=tol, fine_values=fine)
    out["curve"] = convergence_curve(data, func)
    return out


# --------------------------------------------------------------------------------- ensemble
_CHI2_STREAMS = {}


def _chi2_stream(dof):
    """Fixed random draws behind _chi2_p_estimated for runs with the given degrees of freedom
    (None = error known exactly): standard normal z (draws x runs) and c = chi2_d / d
    (draws x runs; 1 for an exact error).

    numpy's RandomState with a fixed seed: its stream is frozen by numpy's compatibility policy,
    and chi-square draws are built as sums of squared normals, so the same inputs give the same
    p value on every call and every machine. The draws are cached per tuple of dof.
    """
    key = tuple(dof)
    if key not in _CHI2_STREAMS:
        if len(_CHI2_STREAMS) >= 16:
            _CHI2_STREAMS.clear()
        rs = np.random.RandomState(CHI2_SEED)
        z = rs.standard_normal((CHI2_DRAWS, len(key)))
        c = np.ones((CHI2_DRAWS, len(key)))
        for i, d in enumerate(key):
            if d is None:
                continue
            acc = np.zeros(CHI2_DRAWS)
            for _ in range(d):                      # d standard normals per draw, one column at a time
                acc += rs.standard_normal(CHI2_DRAWS) ** 2
            c[:, i] = acc / d
        _CHI2_STREAMS[key] = (z, c)
    return _CHI2_STREAMS[key]


def _chi2_p_estimated(chi2, e, dof):
    """P(chi-square at least as large | one true value) when the single-run errors e are estimates
    with dof degrees of freedom. Returns (p, mean of the simulated chi-square, number of draws
    that reached the observed chi-square). With 0 such draws p is only an upper bound.

    Parametric bootstrap (Krishnamoorthy, Lu and Mathew 2007): runs are drawn as N(0, e_i^2) and
    their reported errors as e_i * sqrt(chi2_d / d), and the same statistic is computed for each
    draw. CHI2_DRAWS = 20000 draws make p stable to about 0.004 at worst (0.0015 near 0.05); p
    cannot be smaller than 1 / (CHI2_DRAWS + 1).
    """
    z, c = _chi2_stream(dof)
    w = 1.0 / (e * e * c)
    v = z * e
    sw = w.sum(axis=1)
    sim = (w * v * v).sum(axis=1) - (w * v).sum(axis=1) ** 2 / sw
    hits = int(np.count_nonzero(sim >= chi2))
    p = (hits + 1.0) / (CHI2_DRAWS + 1.0)
    return p, float(sim.mean()), hits


def _dof_list(err_dof, n):
    """err_dof as a list of n entries, each a positive int or None (error taken as exact)."""
    if err_dof is None:
        return [None] * n
    seq = list(err_dof) if isinstance(err_dof, (list, tuple, np.ndarray)) else [err_dof] * n
    if len(seq) != n:
        raise ValueError(f"err_dof has {len(seq)} entries for {n} runs")
    out = []
    for d in seq:
        if d is None or (isinstance(d, float) and not math.isfinite(d)):
            out.append(None)
            continue
        if isinstance(d, (bool, np.bool_)) or float(d) != int(d) or int(d) < 1:
            raise ValueError(f"err_dof must be positive integers (or None), got {d!r}")
        out.append(int(d))
    return out


def ensemble_stats(values, errors=None, err_dof=None):
    """Statistics over independent runs.

    errors: the single-run errors, when available. err_dof: their degrees of freedom (None, one
    int for all runs, or one per run; for example 9 for the standard error of 10 block means).

    mean is the plain (unweighted) mean of the runs; std, sem and ci95 belong to it. With errors,
    the question "is the scatter between runs explained by the single-run errors?" is answered by
    chi-square about the inverse-variance weighted mean (weighted_mean), which is the statistic
    that follows chi-square with n - 1 degrees of freedom when the errors differ between runs:
      chi2_red     chi-square / (n - 1)
      chi2_red_expected   its expected value if the errors explain the scatter: 1 for exact
                   errors, about d / (d - 2) for errors with d degrees of freedom
      chi2_p       probability of a chi-square at least this large if they do
      chi2_p_method  how chi2_p was obtained: errors taken as exact (err_dof None), or
                   allowing for errors estimated with the given degrees of freedom. In the
                   second case chi2_p cannot be smaller than 1 / (CHI2_DRAWS + 1); when it is
                   at that floor the method text says that chi2_p is an upper bound
    A run whose err_dof entry is None is treated as having an exact error.
    """
    v = np.asarray(values, dtype=float)
    n = v.size
    out = {"n": int(n), "mean": float(v.mean()) if n else float("nan")}
    if n < 2:
        out.update(std=float("nan"), sem=float("nan"), ci95=float("nan"))
        return out
    sd = float(v.std(ddof=1))
    sem = sd / math.sqrt(n)
    out.update(std=sd, sem=sem, ci95=float(_st.t.ppf(0.975, n - 1)) * sem)
    if errors is not None:
        e = np.asarray(errors, dtype=float)
        if e.size == n and np.all(np.isfinite(e)) and np.all(e > 0):
            dof = _dof_list(err_dof, n)
            rms = float(math.sqrt((e ** 2).mean()))
            w = 1.0 / (e * e)
            wmean = float((w * v).sum() / w.sum())
            chi2 = float((w * (v - wmean) ** 2).sum())
            if all(d is None for d in dof):
                p, expected = float(_st.chi2.sf(chi2, n - 1)), 1.0
                method = "chi-square with n-1 degrees of freedom; single-run errors taken as exact"
            else:
                p, sim_mean, hits = _chi2_p_estimated(chi2, e, dof)
                expected = sim_mean / (n - 1)
                known = sorted({d for d in dof if d is not None})
                method = (f"parametric bootstrap, {CHI2_DRAWS} fixed-seed draws; single-run errors estimated with "
                          f"{'/'.join(str(d) for d in known)} degrees of freedom"
                          + ("; runs without err_dof taken as exact" if any(d is None for d in dof) else "")
                          + (f"; no draw reached the observed chi-square, so chi2_p is an upper bound (p < {p:.0e})"
                             if hits == 0 else ""))
            out.update(err_single_rms=rms, scatter_ratio=sd / rms, weighted_mean=wmean, chi2_red=chi2 / (n - 1),
                       chi2_red_expected=expected, chi2_p=p, chi2_p_method=method,
                       scatter_explained_by_single_run_error=bool(p >= 0.05))
    return out


# ------------------------------------------------------------------------------ result files
META_KEYS = ("engine", "force_field", "charge_method", "replica", "seed", "base_pid", "code_commit")
BUILDER_KEYS = ("force_field_used", "seed_applied", "charge_method_applied")


class _RunMeta(dict):
    """Result of run_meta(). for_pid is the PID the labels were checked against (None: not checked),
    so write_result can tell labels of another run from labels of the run it is writing."""
    for_pid = None


def _read_json_object(path):
    """The JSON object in a file, or None when the file is missing, unreadable or something else."""
    try:
        d = json.loads(Path(path).read_text())
    except (ValueError, OSError):
        return None
    return d if isinstance(d, dict) else None


def builder_meta(pid, run_meta_path, directory=None):
    """What the structure builder actually did, from <PID>_builder_meta.json (written by
    1.AmorphousGeneration/apg_meta.py): the force field and charge scheme it applied and the seed
    it used. Empty strings when the record is missing, for example for structures built before the
    record existed, or when it names another PID.

    The record is looked for in POLYMER_DATA/MODEL/<PID>/ next to the folder of the run record
    (run_meta_path, may be None), then in directory itself, then in MODEL/<PID>/ two levels above
    directory (directory = POLYMER_DATA/STRUCTURE/<PID>/ in the pipeline).
    """
    out = {k: "" for k in BUILDER_KEYS}
    if not pid:
        return out
    name = f"{pid}_builder_meta.json"
    places = []
    if run_meta_path:
        places.append(Path(run_meta_path).resolve().parent.parent / "MODEL" / pid / name)
    if directory is not None:
        places.append(Path(directory) / name)
        places.append(Path(directory).resolve().parent.parent / "MODEL" / pid / name)
    for f in places:
        d = _read_json_object(f) if f.is_file() else None
        if d is not None and d.get("pid", pid) == pid:
            out.update({k: str(d.get(k, "")) for k in BUILDER_KEYS})
            break
    return out


def run_meta(pid=None, directory=None):
    """Run labels for the result files of one PID.

    With pid (the way write_result calls it): the run record written by Files/config.sh is used
    only if its "pid" equals pid, compared as strings ("0012" and "12" are different PIDs). It is
    taken from $ADEPT_RUN_META (meta_source "env"), else from run_meta.<PID>.json in RESULTS/ two
    levels above directory (POLYMER_DATA/STRUCTURE/<PID>/ -> POLYMER_DATA/RESULTS/; meta_source
    "found"), else every label is an empty string (meta_source "none"). Settings left in the
    environment are not used in that case: they describe the current shell, not necessarily this
    structure. A hand-made record with no "pid" key at all names no other run and is used as given.

    Without pid (older callers): $ADEPT_RUN_META when it exists, whatever PID it names, else the
    ADEPT_* environment variables. write_result does not trust such labels; it looks them up again
    for the PID it writes.

    force_field is the one requested; force_field_used, seed_applied and charge_method_applied
    come from the builder's own record (see builder_meta) and are empty when it is missing.
    """
    env_path = os.environ.get("ADEPT_RUN_META", "")
    out = _RunMeta()
    if pid is None:
        rec = _read_json_object(env_path) if env_path else None
        if rec is not None:
            out.update({k: rec.get(k, "") for k in META_KEYS})
            out.update(builder_meta(rec.get("pid", ""), env_path))
            out["meta_source"] = "env"
            return out
        env = {"engine": "ADEPT_ENGINE", "force_field": "ADEPT_FORCE_FIELD", "charge_method": "CHARGE_METHOD",
               "replica": "ADEPT_REPLICA", "seed": "ADEPT_SEED", "base_pid": "ADEPT_BASE_PID",
               "code_commit": "ADEPT_CODE_COMMIT"}
        out.update({k: os.environ.get(v, "") for k, v in env.items()})
        out.update({k: "" for k in BUILDER_KEYS})
        out["meta_source"] = "none"
        return out
    pid = str(pid)
    directory = Path("." if directory is None else directory)
    rec, source, rec_path = None, "none", None
    if env_path:
        d = _read_json_object(env_path)
        if d is not None and d.get("pid", pid) == pid:
            rec, source, rec_path = d, "env", env_path
    if rec is None:
        f = directory.resolve().parent.parent / "RESULTS" / f"run_meta.{pid}.json"
        d = _read_json_object(f) if f.is_file() else None
        if d is not None and d.get("pid", pid) == pid:
            rec, source, rec_path = d, "found", f
    out.update({k: (rec.get(k, "") if rec is not None else "") for k in META_KEYS})
    out.update(builder_meta(pid, rec_path, directory))
    out["meta_source"] = source
    out.for_pid = pid
    return out


def result_path(pid, prop, directory="."):
    return Path(directory) / f"{pid}_{prop}.result.json"


def _clean(o):
    """Make numpy scalars and non-finite floats JSON-safe (NaN and inf become null)."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(float(o)) else None
    return o


def _is_number(v):
    return isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_))


def _is_finite_number(v):
    return _is_number(v) and math.isfinite(float(v))


def write_result(pid, prop, value, units, err=None, err_method=None, err_reliable=None,
                 convergence=None, method="", details=None, meta=None, directory=".", err_dof=None):
    """Write <PID>_<PROPERTY>.result.json. Returns the path.

    value that is not a finite number is written as null with "valid": false, so a reader never
    has to guess whether a result exists. err_dof: degrees of freedom of the single-run error
    (for example 9 for the standard error of 10 block means), null when unknown.

    meta: the run labels. Leave it out, or pass run_meta(): the labels are then looked up for
    this pid (see run_meta), so labels of another run are never copied in. A plain dict is
    written as given. When no run record is found one WARNING line goes to stderr.
    """
    pid = str(pid)
    if meta is None or (isinstance(meta, _RunMeta) and meta.for_pid != pid):
        meta = run_meta(pid, directory)
    valid = _is_finite_number(value)
    rec = {
        "schema": SCHEMA,
        "pid": pid,
        "property": prop,
        "value": value if valid else None,
        "valid": valid,
        "units": units,
        "err_single": err,
        "err_method": err_method,
        "err_dof": None if err_dof is None else int(err_dof),
        "err_reliable": err_reliable,
        "converged": None if convergence is None else convergence.get("status"),
        "convergence": convergence,
        "method": method,
        "details": details or {},
        "meta": dict(meta),
    }
    path = result_path(pid, prop, directory)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(_clean(rec), indent=1, allow_nan=False) + "\n")
    tmp.replace(path)
    if isinstance(meta, _RunMeta) and meta.get("meta_source") == "none":
        print(f"[adept_stats] WARNING: {path.name} carries no run labels: no run record for PID {pid} "
              f"($ADEPT_RUN_META unset or for another PID, and no RESULTS/run_meta.{pid}.json found)", file=sys.stderr)
    return path


def read_result(path):
    """Read a result file. Raises ValueError with a one-line message for anything that is not a
    usable result file (not JSON, wrong schema, pid/property/value missing, wrong types), and
    OSError when the file cannot be opened.

    Files written before "valid" and "err_dof" existed are accepted: valid is then set to
    (value is a finite number) and err_dof to None.
    """
    def bad(why):
        raise ValueError(f"{path}: not a usable result file ({why})")

    def no_constant(name):
        raise ValueError(f"{name} is not a JSON number")

    try:
        rec = json.loads(Path(path).read_text(), parse_constant=no_constant)
    except ValueError as exc:                      # includes JSONDecodeError and UnicodeDecodeError
        bad("not valid JSON: " + " ".join(str(exc).split())[:120])
    if not isinstance(rec, dict):
        bad("the top level is not a JSON object")
    if rec.get("schema") != SCHEMA:
        raise ValueError(f"{path}: schema {rec.get('schema')!r}, expected {SCHEMA!r}")
    for key in ("pid", "property", "value"):
        if key not in rec:
            bad(f"key '{key}' is missing")
    for key in ("pid", "property"):
        if not isinstance(rec[key], str) or not rec[key]:
            bad(f"'{key}' must be a non-empty string")
    if rec["value"] is not None and not _is_finite_number(rec["value"]):
        bad("'value' must be a finite number or null")
    if rec.get("err_single") is not None and not _is_finite_number(rec["err_single"]):
        bad("'err_single' must be a finite number or null")
    for key, kind, name in (("units", str, "a string"), ("converged", str, "a string"), ("meta", dict, "an object"),
                            ("details", dict, "an object"), ("convergence", dict, "an object"),
                            ("err_reliable", bool, "true or false"), ("valid", bool, "true or false")):
        if rec.get(key) is not None and not isinstance(rec[key], kind):
            bad(f"'{key}' must be {name} or null")
    dof = rec.get("err_dof")
    if dof is not None and (isinstance(dof, bool) or not isinstance(dof, int) or dof < 1):
        bad("'err_dof' must be a positive integer or null")
    if rec.get("valid") is None:
        rec["valid"] = rec["value"] is not None
    rec.setdefault("err_dof", None)
    return rec
