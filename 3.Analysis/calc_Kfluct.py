#!/usr/bin/env python3
"""Isothermal bulk modulus from the volume fluctuations of the EMD NPT run. No new simulation.

Usage: calc_Kfluct.py PID [--skip 0.1] [--blocks 5] [--short-blocks 20]
       (run in POLYMER_DATA/STRUCTURE/<PID>)

Reads  ../../EMD/<PID>/<PID>_npt_properties.dat   temperature (K), energy, pressure, volume (A^3),
                                                  density; one row every 100 steps of the 8 ns NPT run
Writes <PID>_KFLUCT_result.dat                    K_T = kB <T> <V> / <dV^2>, long windows    [GPa]
       <PID>_KFLUCT_SHORT_result.dat              the same from short windows                [GPa]
       <PID>_KFLUCT_FIT_result.dat                fitted long-window limit (see below)       [GPa]
       <PID>_kfluct_window.dat                    K against window length: window (ns), blocks, K,
                                                  block standard error, fitted K
       <PID>_kfluct.json                          the values, their standard errors, the window lengths,
                                                  the fit, the whole-record value and the settings

K is reported at two window lengths. The record (after --skip) is cut into equal blocks, K is
computed in each block and the blocks are averaged: 5 blocks (about 1.4 ns each) for the main
value and 20 blocks (about 0.36 ns each) for the short-window value. The volume variance grows
with the window, because slower volume relaxation contributes, so the long-window K is the lower
of the two. Read the difference as a check: a few percent means K no longer depends on the
window; more than that means the glass is still relaxing on the nanosecond scale and the
long-window value is an upper bound on the relaxed bulk modulus.

The full dependence is written to <PID>_kfluct_window.dat for block counts from 2 to 160
(windows from about 3.6 ns down to 0.045 ns for the default record). The curve
    K(window) = K_inf + A exp(-window / t0)
is fitted to the points with at least 4 blocks, weighted by their standard errors, and K_inf is
written as KFLUCT_FIT. Treat KFLUCT_FIT with care: the form assumes K levels off, and a glass that
is still relaxing does not show where. On the pilot polymers other forms that fit equally well
gave a different limit (a power law left it undetermined), and the fitted limit sat a few percent
above the longest-window points except where the curve was already flat. The points share one
record, so the fit's standard error is too small. The JSON also gives the change in K per tenfold
longer window (from a straight-line fit against log10(window) over windows of 0.1 ns and longer);
KFLUCT_FIT is reliable when that change is within a few percent of K.

None of these values depends on the hold time of the strain-step method behind K_MD.csv, which reads
about 1.5 times higher.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

WINDOW_BLOCKS = (2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 100, 128, 160)

KB = 1.380649e-23          # J/K
A3_TO_M3 = 1.0e-30


def k_fluct(temp, vol):
    return KB * temp.mean() * vol.mean() / vol.var() / A3_TO_M3 / 1.0e9


def k_blocks(d, n):
    kb = np.array([k_fluct(b[:, 0], b[:, 1]) for b in np.array_split(d, n)])
    return float(kb.mean()), float(kb.std(ddof=1) / np.sqrt(n))


def window_curve(d, row_ps, min_rows=200):
    """K, its block standard error and the window length (ns) for each block count."""
    out = []
    for n in WINDOW_BLOCKS:
        if len(d) // n < min_rows:
            break
        k, e = k_blocks(d, n)
        out.append((len(d) * row_ps / n / 1000.0, n, k, e))
    return np.array(out)


def fit_plateau(w):
    """Fit K = K_inf + A exp(-window/t0) to the points with at least 4 blocks. Returns a dict or None."""
    try:
        from scipy.optimize import curve_fit
    except ImportError:
        print("[kfluct] WARNING: scipy not available; no fit")
        return None
    m = w[:, 1] >= 4
    if m.sum() < 5:
        return None
    t, k, e = w[m, 0], w[m, 2], w[m, 3]
    f = lambda x, kinf, a, t0: kinf + a * np.exp(-x / t0)
    try:
        po, pc = curve_fit(f, t, k, p0=(k.min(), max(k.max() - k.min(), 0.01), 0.2), sigma=e,
                           bounds=((0.0, 0.0, 0.01), (np.inf, np.inf, 100.0)), maxfev=20000)
    except (RuntimeError, ValueError) as exc:
        print(f"[kfluct] WARNING: fit failed ({exc})")
        return None
    se = float(np.sqrt(pc[0, 0])) if np.isfinite(pc[0, 0]) else float("nan")
    return dict(K_inf_GPa=float(po[0]), K_inf_fit_se_GPa=se, A_GPa=float(po[1]), t0_ns=float(po[2]),
                points=int(m.sum()), form="K_inf + A exp(-window/t0)")


def main():
    ap = argparse.ArgumentParser(description="Bulk modulus from NPT volume fluctuations")
    ap.add_argument("pid")
    ap.add_argument("--skip", type=float, default=0.1, help="fraction of the record dropped at the start")
    ap.add_argument("--blocks", type=int, default=5, help="blocks for the main (long-window) value")
    ap.add_argument("--short-blocks", type=int, default=20, help="blocks for the short-window value")
    ap.add_argument("--row-ps", type=float, default=0.1, help="time between rows of the record (ps)")
    ap.add_argument("--file", default=None, help="record to read (default ../../EMD/PID/PID_npt_properties.dat)")
    a = ap.parse_args()
    pid = a.pid
    path = Path(a.file or f"../../EMD/{pid}/{pid}_npt_properties.dat")
    if not path.exists():
        sys.exit(f"[kfluct] {path} not found")
    d = np.loadtxt(path, comments="#", usecols=(0, 3))
    d = d[int(a.skip * len(d)):]
    if len(d) < 100 * max(a.blocks, a.short_blocks):
        sys.exit(f"[kfluct] only {len(d)} rows in {path}")
    k = k_fluct(d[:, 0], d[:, 1])
    k_long, e_long = k_blocks(d, a.blocks)
    k_short, e_short = k_blocks(d, a.short_blocks)
    w_long = len(d) * a.row_ps / a.blocks / 1000.0
    w_short = len(d) * a.row_ps / a.short_blocks / 1000.0
    diff = (k_short - k_long) / k_long
    w = window_curve(d, a.row_ps)
    fit = fit_plateau(w) if len(w) else None
    kfit = (fit["K_inf_GPa"] + fit["A_GPa"] * np.exp(-w[:, 0] / fit["t0_ns"])) if fit else np.full(len(w), np.nan)
    ml = w[:, 0] >= 0.1
    slope = float(np.polyfit(np.log10(w[ml, 0]), w[ml, 2], 1)[0]) if ml.sum() >= 3 else float("nan")
    with open(f"{pid}_kfluct_window.dat", "w") as fh:
        fh.write("# window_ns blocks K_GPa block_sem_GPa K_fit_GPa\n")
        for (wn, nb, kk, ee), kf_ in zip(w, kfit):
            fh.write(f"{wn:.4f} {int(nb)} {kk:.4f} {ee:.4f} {kf_:.4f}\n")
    fit_file = Path(f"{pid}_KFLUCT_FIT_result.dat")
    if fit:
        fit_file.write_text(f"{fit['K_inf_GPa']:.6g}\n")
    elif fit_file.exists():
        fit_file.unlink()
    drift = float((d[-len(d) // 5:, 1].mean() - d[:len(d) // 5, 1].mean()) / d[:, 1].mean())
    Path(f"{pid}_KFLUCT_result.dat").write_text(f"{k_long:.6g}\n")
    Path(f"{pid}_KFLUCT_SHORT_result.dat").write_text(f"{k_short:.6g}\n")
    with open(f"{pid}_kfluct.json", "w") as fh:
        json.dump(dict(pid=pid, K_fluct_GPa=k_long, block_sem_GPa=e_long, blocks=a.blocks, window_ns=w_long,
                       K_fluct_short_GPa=k_short, short_block_sem_GPa=e_short, short_blocks=a.short_blocks,
                       short_window_ns=w_short, short_minus_long_fraction=diff, whole_record_GPa=k,
                       fit=fit, K_change_per_decade_GPa=slope,
                       rows=len(d), skip=a.skip, row_ps=a.row_ps, temperature_K=float(d[:, 0].mean()),
                       volume_A3=float(d[:, 1].mean()), volume_drift_fraction=drift), fh, indent=1)
    # ADEPT2 result file: the long-window value with its block standard error; the convergence
    # check is the trend of K through the short windows in time order
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import adept_stats as A
        kb_short = [k_fluct(b[:, 0], b[:, 1]) for b in np.array_split(d, a.short_blocks)]
        conv = A.trend_test(kb_short, value=k_short, tol=0.05)
        conv["curve"] = A.convergence_curve(d, lambda x: k_blocks(x, a.blocks)[0])
        rel = A.function_reliability(d, lambda x: k_fluct(x[:, 0], x[:, 1]))
        A.write_result(pid, "KFLUCT", k_long, "GPa", err=e_long, err_method=f"standard error of {a.blocks} blocks",
                       err_reliable=rel["err_reliable"], convergence=conv,
                       method="K = kB<T><V>/var(V) from the NPT record, averaged over blocks",
                       details=dict(window_ns=w_long, K_short_GPa=k_short, K_short_err_GPa=e_short,
                                    short_window_ns=w_short, K_fit_GPa=fit["K_inf_GPa"] if fit else None,
                                    K_change_per_decade_GPa=slope, volume_drift_fraction=drift,
                                    block_r1=rel["block_r1"], trend_p=rel["trend_p"],
                                    note="the value depends on the window length; see <PID>_kfluct_window.dat"),
                       meta=A.run_meta())
    except Exception as exc:                       # the result file is an addition; never fail the step on it
        print(f"[kfluct] WARNING: ADEPT2 result file not written ({exc})")
    print(f"[kfluct] K = {k_long:.3f} +/- {e_long:.3f} GPa from {w_long:.2f} ns windows; "
          f"{k_short:.3f} +/- {e_short:.3f} GPa from {w_short:.2f} ns windows ({100 * diff:+.1f}%); "
          f"whole record {k:.3f}; {len(d)} rows; volume drift first to last fifth {100 * drift:+.2f}%")
    if fit:
        print(f"[kfluct] fitted long-window limit {fit['K_inf_GPa']:.3f} GPa (t0 {fit['t0_ns']:.2f} ns, "
              f"{fit['points']} windows); K changes by {slope:+.3f} GPa per tenfold longer window")
        if abs(slope) > 0.05 * k_long:
            print("[kfluct] NOTE: K still changes by more than 5% per tenfold longer window; the fitted "
                  "limit assumes a plateau that the record does not show")
    if abs(diff) > 0.05:
        print("[kfluct] NOTE: K depends on the window by more than 5%; the glass is still relaxing and the "
              "long-window value is an upper bound on the relaxed bulk modulus")
    if abs(drift) > 0.005:
        print("[kfluct] WARNING: the volume is still drifting; a drift adds to the variance and lowers K")


if __name__ == "__main__":
    main()
