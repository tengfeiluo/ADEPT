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
than the correlation time of the data.

Convergence. The record is cut into blocks, the property is computed in each block, and a
straight line is fitted through the block values. "drift" is the fitted change from the first
block to the last. The status is
    drifting      the drift is statistically significant and larger than the tolerance
    converged     the drift and its 95% uncertainty both fit inside the tolerance
    undetermined  neither: the record is too noisy to show a drift of the size of the tolerance
The tolerance is a fraction of the value (default 1%) and is set per property.

Ensemble. For n independent runs: mean, sample standard deviation, standard error, and the 95%
confidence half-width from Student's t. When single-run errors are given, reduced chi-square
tests whether the scatter between runs is explained by them. In a glass it usually is not: each
built sample is frozen in a different structure, so the between-sample scatter is the larger and
the right error bar for the material.

All functions are checked against series with known answers in tests/test_adept_stats.py.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats as _st

SCHEMA = "adept2-result-1"
MIN_NEFF = 50          # fewer independent samples than this: single-run error marked unreliable
ERR_BLOCKS = 10        # blocks behind every single-run error bar
R1_BLOCKS = 40         # blocks for the slow-mode check
R1_LIMIT = 0.3         # neighboring block means correlated more than this: error marked unreliable
ACF_WINDOW_C = 5.0     # autocorrelation sum stops at the first lag M >= ACF_WINDOW_C * tau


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


def blocking_curve(x, min_blocks=16):
    """Flyvbjerg-Petersen blocking. Rows: block size, number of blocks, sem, uncertainty of sem."""
    x = np.asarray(x, dtype=float)
    rows, size = [], 1
    while x.size >= min_blocks:
        nb = x.size
        sem = x.std(ddof=1) / math.sqrt(nb)
        rows.append((size, nb, sem, sem / math.sqrt(2.0 * (nb - 1))))
        x = 0.5 * (x[0:2 * (nb // 2):2] + x[1:2 * (nb // 2):2])
        size *= 2
    return np.array(rows)


def blocking_sem(x, min_blocks=16):
    """Plateau of the blocking curve. Returns (sem, block_size, plateau_found).

    The plateau is the first level whose sem agrees, within its own uncertainty, with every later
    level. Without a plateau the largest value is returned (a lower bound).
    """
    cur = blocking_curve(x, min_blocks)
    if cur.shape[0] == 0:
        return float("nan"), 0, False
    for i in range(cur.shape[0] - 1):
        if np.all(np.abs(cur[i + 1:, 2] - cur[i, 2]) <= cur[i + 1:, 3] + cur[i, 3]):
            return float(cur[i, 2]), int(cur[i, 0]), True
    j = int(np.argmax(cur[:, 2]))
    return float(cur[j, 2]), int(cur[j, 0]), False


def block_r1(x, n_blocks=R1_BLOCKS):
    """Lag-1 correlation between neighboring block means. Near 0 when the blocks are independent;
    clearly positive when a mode slower than the blocks is present."""
    m = np.array([b.mean() for b in np.array_split(np.asarray(x, dtype=float), n_blocks)])
    d = m - m.mean()
    den = float((d * d).sum())
    return float((d[1:] * d[:-1]).sum() / den) if den > 0 else 0.0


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
    """Start index that maximizes the number of independent samples in x[t0:] (Chodera, 2016).

    Returns (t0, g, n_eff). Only the first 3/4 of the record is searched.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    best = (0, 1.0, 0.0)
    for t0 in np.unique(np.linspace(0, int(0.75 * n), n_grid).astype(int)):
        g, _, _ = statistical_inefficiency(x[t0:])
        n_eff = (n - t0) / g
        if n_eff > best[2]:
            best = (int(t0), g, n_eff)
    return best


# ----------------------------------------------------------------------- derived quantities
def _blocks(data, n_blocks):
    data = np.asarray(data, dtype=float)
    if data.shape[0] < 2 * n_blocks:
        raise ValueError(f"record of {data.shape[0]} rows is too short for {n_blocks} blocks")
    return np.array_split(data, n_blocks)


def function_reliability(data, func, n_blocks=ERR_BLOCKS, r1_blocks=R1_BLOCKS):
    """Reliability of a block-based error bar on func(data), the counterpart of the flag in
    series_stats for a derived quantity.

    func is evaluated on r1_blocks consecutive blocks; neighboring values must be uncorrelated
    (lag-1 correlation <= R1_LIMIT) and the n_blocks block values must show no significant
    straight-line trend (p >= 0.05). There is no autocorrelation-time test here, because a derived
    quantity has no single series to take it from. Records shorter than 4 * r1_blocks samples are
    marked unreliable.
    """
    data = np.asarray(data, dtype=float)
    if data.shape[0] < 4 * r1_blocks:
        return {"block_r1": None, "trend_p": None, "err_reliable": False}
    v = np.array([float(func(b)) for b in _blocks(data, r1_blocks)])
    if not np.all(np.isfinite(v)):
        return {"block_r1": None, "trend_p": None, "err_reliable": False}
    d = v - v.mean()
    den = float((d * d).sum())
    r1 = float((d[1:] * d[:-1]).sum() / den) if den > 0 else 0.0
    bv = np.array([float(func(b)) for b in _blocks(data, n_blocks)])
    p_trend = float(_st.linregress(np.arange(n_blocks), bv).pvalue) if np.ptp(bv) > 0 else 1.0
    return {"block_r1": r1, "trend_p": p_trend, "err_reliable": bool(r1 <= R1_LIMIT and p_trend >= 0.05)}


def function_stats(data, func, n_blocks=10):
    """func(data) with a delete-one-block jackknife error.

    data: array whose first axis is time. func: maps such an array to a number.
    Returns value, err, the per-block values, the jackknife bias estimate and the reliability
    flag of function_reliability.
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
        "n_blocks": int(n_blocks),
        "block_values": [float(func(b)) for b in blocks],
        "jackknife_bias": float((n_blocks - 1) * (loo.mean() - full)),
        "n_samples": int(data.shape[0]),
    }
    out.update(function_reliability(data, func, n_blocks))
    return out


# ------------------------------------------------------------------------------ convergence
def trend_test(block_values, value=None, tol=0.01, alpha=0.05):
    """Straight-line trend through equally spaced block values.

    drift is the fitted change from the first block to the last; tol is a fraction of |value|
    (the mean of the block values when value is not given). See the module docstring for status.
    """
    y = np.asarray(block_values, dtype=float)
    n = y.size
    if n < 4:
        raise ValueError("trend_test needs at least 4 blocks")
    t = np.arange(n, dtype=float)
    fit = _st.linregress(t, y)
    span = n - 1
    drift, drift_err = fit.slope * span, fit.stderr * span
    ref = abs(float(np.mean(y)) if value is None else float(value))
    tcrit = float(_st.t.ppf(1.0 - alpha / 2.0, n - 2))
    limit = tol * ref
    significant = abs(drift) > tcrit * drift_err
    if significant and abs(drift) > limit:
        status = "drifting"
    elif abs(drift) + tcrit * drift_err <= limit:
        status = "converged"
    else:
        status = "undetermined"
    return {
        "status": status,
        "drift": float(drift),
        "drift_err": float(drift_err),
        "drift_rel": float(drift / ref) if ref > 0 else float("nan"),
        "drift_resolution_rel": float(tcrit * drift_err / ref) if ref > 0 else float("nan"),
        "p_value": float(fit.pvalue),
        "tol_rel": float(tol),
        "n_blocks": int(n),
    }


def convergence_curve(data, func, fractions=(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)):
    """func on the first fraction f of the record, for each f. Rows: [f, value]."""
    data = np.asarray(data, dtype=float)
    n = data.shape[0]
    return [[float(f), float(func(data[:max(2, int(round(f * n)))]))] for f in fractions]


def series_convergence(x, tol=0.01, n_blocks=10):
    """trend_test and convergence_curve for the mean of a series."""
    x = np.asarray(x, dtype=float)
    out = trend_test([b.mean() for b in _blocks(x, n_blocks)], value=x.mean(), tol=tol)
    out["curve"] = convergence_curve(x, np.mean)
    return out


def function_convergence(data, func, value, block_values, tol=0.01):
    """trend_test and convergence_curve for a derived quantity (block_values from function_stats)."""
    out = trend_test(block_values, value=value, tol=tol)
    out["curve"] = convergence_curve(data, func)
    return out


# --------------------------------------------------------------------------------- ensemble
def ensemble_stats(values, errors=None):
    """Statistics over independent runs. errors: the single-run errors, when available."""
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
            rms = float(math.sqrt((e ** 2).mean()))
            chi2 = float((((v - v.mean()) / e) ** 2).sum())
            p = float(_st.chi2.sf(chi2, n - 1))
            out.update(err_single_rms=rms, scatter_ratio=sd / rms, chi2_red=chi2 / (n - 1),
                       chi2_p=p, scatter_explained_by_single_run_error=bool(p >= 0.05))
    return out


# ------------------------------------------------------------------------------ result files
META_KEYS = ("engine", "force_field", "charge_method", "replica", "seed", "base_pid", "code_commit")
BUILDER_KEYS = ("force_field_used", "seed_applied")


def builder_meta(pid, run_meta_path):
    """What the structure builder actually did, from POLYMER_DATA/MODEL/<PID>/<PID>_builder_meta.json
    (written by 1.AmorphousGeneration/apg_meta.py). Empty strings when the record is missing,
    for example for structures built before the record existed."""
    out = {k: "" for k in BUILDER_KEYS}
    if pid and run_meta_path:
        f = Path(run_meta_path).resolve().parent.parent / "MODEL" / pid / f"{pid}_builder_meta.json"
        if f.is_file():
            try:
                d = json.loads(f.read_text())
                out.update({k: str(d.get(k, "")) for k in BUILDER_KEYS})
            except (ValueError, OSError):
                pass
    return out


def run_meta():
    """Run settings for the result files: $ADEPT_RUN_META (a JSON file written by Files/config.sh)
    when it exists, else the ADEPT_* environment variables, else empty strings.

    force_field is the one requested; force_field_used and seed_applied come from the builder's
    own record (see builder_meta) and are empty when that record is missing."""
    import os
    path = os.environ.get("ADEPT_RUN_META", "")
    if path and Path(path).is_file():
        try:
            d = json.loads(Path(path).read_text())
            out = {k: d.get(k, "") for k in META_KEYS}
            out.update(builder_meta(d.get("pid", ""), path))
            return out
        except (ValueError, OSError):
            pass
    env = {"engine": "ADEPT_ENGINE", "force_field": "ADEPT_FORCE_FIELD", "charge_method": "CHARGE_METHOD",
           "replica": "ADEPT_REPLICA", "seed": "ADEPT_SEED", "base_pid": "ADEPT_BASE_PID",
           "code_commit": "ADEPT_CODE_COMMIT"}
    out = {k: os.environ.get(v, "") for k, v in env.items()}
    out.update({k: "" for k in BUILDER_KEYS})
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


def write_result(pid, prop, value, units, err=None, err_method=None, err_reliable=None,
                 convergence=None, method="", details=None, meta=None, directory="."):
    """Write <PID>_<PROPERTY>.result.json. Returns the path."""
    rec = {
        "schema": SCHEMA,
        "pid": pid,
        "property": prop,
        "value": value,
        "units": units,
        "err_single": err,
        "err_method": err_method,
        "err_reliable": err_reliable,
        "converged": None if convergence is None else convergence.get("status"),
        "convergence": convergence,
        "method": method,
        "details": details or {},
        "meta": meta or {},
    }
    path = result_path(pid, prop, directory)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(_clean(rec), indent=1, allow_nan=False) + "\n")
    tmp.replace(path)
    return path


def read_result(path):
    rec = json.loads(Path(path).read_text())
    if rec.get("schema") != SCHEMA:
        raise ValueError(f"{path}: schema {rec.get('schema')!r}, expected {SCHEMA!r}")
    return rec
