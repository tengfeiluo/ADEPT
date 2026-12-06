#!/usr/bin/env python3
"""Time average of one column of a property record, in the ADEPT2 result format.

Usage: calc_series.py PID PROPERTY --file FILE --col N --units U [--dt-ps 0.1] [--skip 0.1]
                      [--auto-equil] [--tol 0.01] [--scale 1.0] [--outdir .]

Reads  FILE              whitespace-separated numbers, '#' comment lines ignored; --col is 1-based
Writes <PID>_<PROPERTY>.result.json   value, single-run error, convergence status and curve

--skip      fraction of the record dropped from the start (default 0.1; at least 0, below 1)
--auto-equil  choose the start that maximizes the number of independent samples instead
--tol       convergence tolerance as a fraction of the value (default 0.01)
--scale     factor applied to the column (unit conversion)

The error bar is the standard error of 10 block means, 9 degrees of freedom (see adept_stats.py).
Example, density of the 8 ns NPT run:
    calc_series.py P020001 DENSITY --file ../../EMD/P020001/P020001_npt_properties.dat --col 5 --units g/cm3

Exit status and messages:
  0  "[OK] ..."    the result file holds a finite value and error.
  1  "[FAIL] ..."  the kept part of the column holds a value that is not a finite number (NaN,
                   inf). The result file is still written, with "value": null and "valid": false,
                   so the collector lists the run as invalid instead of losing it.
  1  "[ERROR] ..." the arguments or the record cannot be used (file missing or not a table of
                   numbers, column out of range, --skip out of range, too few rows). No result
                   file is written.
A result file of the same name from an earlier run is removed at the start, so a run that fails
never leaves an older value in place looking current.

The result file says which rows of which file the value comes from (method, details.source,
details.first_row, details.last_row). This matters for DENSITY: a PID has two densities, see
PROPERTY_NOTES below.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adept_stats as A  # noqa: E402

MIN_SAMPLES = 200      # fewer kept rows than this: no error bar is attempted

# Text copied into details.note for properties that also exist as an older pipeline number, so
# that nobody mistakes one for the other. Neither number is changed by this script.
PROPERTY_NOTES = {
    "DENSITY": ("ADEPT2 density: time average of the density column of the record named in 'source' "
                "(in the pipeline: the NPT production run of the EMD step, "
                "EMD/<PID>/<PID>_npt_properties.dat) over the rows first_row to last_row. "
                "It is not the density of the older RESULTS tables: that one is the mean of the last 25% of "
                "<PID>_density.dat written by the eq2 (21-step equilibration) stage "
                "(3.Analysis/calc_density.py), an earlier and shorter stretch of the simulation. "
                "The two numbers come from different parts of the run and need not agree."),
}


def stop(msg):
    """Argument or input problem: one line, exit status 1, no result file."""
    sys.exit(f"[ERROR] {msg}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pid")
    ap.add_argument("prop")
    ap.add_argument("--file", required=True)
    ap.add_argument("--col", type=int, required=True)
    ap.add_argument("--units", required=True)
    ap.add_argument("--dt-ps", type=float, default=0.1)
    ap.add_argument("--skip", type=float, default=0.1)
    ap.add_argument("--auto-equil", action="store_true")
    ap.add_argument("--tol", type=float, default=0.01)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    # an older result file must not survive a run that fails further down
    old = A.result_path(a.pid, a.prop, a.outdir)
    if old.exists():
        old.unlink()

    if not (a.skip == a.skip and 0.0 <= a.skip < 1.0):
        stop(f"--skip must be at least 0 and below 1 (the fraction of the record dropped from the start), got {a.skip}")
    if not a.dt_ps > 0:
        stop(f"--dt-ps must be positive, got {a.dt_ps}")
    if not np.isfinite(a.scale):
        stop(f"--scale must be a finite number, got {a.scale}")
    if not Path(a.file).is_file():
        stop(f"record {a.file} not found")
    try:
        d = np.loadtxt(a.file, comments="#", ndmin=2)
    except ValueError as exc:
        stop(f"{a.file} is not a table of numbers: {' '.join(str(exc).split())[:200]}")
    if d.shape[0] == 0:
        stop(f"{a.file} holds no data rows")
    if not 1 <= a.col <= d.shape[1]:
        stop(f"--col {a.col} outside 1..{d.shape[1]} in {a.file}")
    x_all = d[:, a.col - 1] * a.scale
    n_all = int(x_all.size)
    finite_all = bool(np.all(np.isfinite(x_all)))
    if a.auto_equil and finite_all and n_all >= MIN_SAMPLES:
        t0, _, _ = A.detect_equilibration(x_all)
    elif a.auto_equil:
        t0 = 0                      # no search on a record with holes or too short; reported below
    else:
        t0 = int(a.skip * n_all)
    x = x_all[t0:]
    if x.size < MIN_SAMPLES:
        stop(f"only {x.size} of the {n_all} rows of {a.file} are left after dropping the first {t0}; "
             f"at least {MIN_SAMPLES} are needed")

    start = "auto" if a.auto_equil else f"skip {a.skip}"
    where = (f"column {a.col} of {Path(a.file).name}, rows {t0 + 1} to {n_all} of {n_all} "
             f"({x.size * a.dt_ps:g} ps; the first {t0} rows dropped)")
    details = dict(dropped_samples=t0, record_ps=x.size * a.dt_ps, source=str(a.file), column=a.col, start=start,
                   first_row=t0 + 1, last_row=n_all, rows_in_file=n_all, dt_ps=a.dt_ps)
    if a.prop in PROPERTY_NOTES:
        details["note"] = PROPERTY_NOTES[a.prop]

    bad = ~np.isfinite(x)
    if bad.any():
        # Not a number in the kept part: there is no value. Say so in the file (contract: value
        # null, valid false) and with a non-zero exit status, instead of "[OK] nan +- nan".
        first = int(np.flatnonzero(bad)[0]) + t0 + 1
        why = f"{int(bad.sum())} of the {x.size} kept rows are not finite numbers (first: data row {first})"
        details.update(n_samples=int(x.size), n_not_finite=int(bad.sum()), first_not_finite_row=first)
        path = A.write_result(a.pid, a.prop, float("nan"), a.units, err=None, err_method=None, err_reliable=False,
                              convergence={"status": "undetermined", "reason": why},
                              method=f"no value: {why}; {where}", details=details, directory=a.outdir)
        print(f"[FAIL] {path.name}: no value, {why} in {where}; written with \"valid\": false")
        sys.exit(1)

    s = A.series_stats(x, dt=a.dt_ps)
    conv = A.series_convergence(x, tol=a.tol)
    details.update({k: s[k] for k in ("std", "n_samples", "n_eff", "err_dof", "err_acf", "n_eff_acf", "err_blocking",
                                      "blocking_plateau", "block_r1", "trend_p")})
    details.update(tau_acf_ps=s["tau_acf"])
    ok = bool(np.isfinite(s["value"]) and np.isfinite(s["err"]))
    path = A.write_result(a.pid, a.prop, s["value"] if ok else float("nan"), a.units, err=s["err"], err_method=s["err_method"],
                          err_reliable=bool(s["err_reliable"]) and ok, convergence=conv, err_dof=s["err_dof"],
                          method=f"time average of {where}; standard error of {A.ERR_BLOCKS} block means", details=details,
                          directory=a.outdir)
    if not ok:
        print(f"[FAIL] {path.name}: value {s['value']} +- {s['err']} is not finite; written with \"valid\": false")
        sys.exit(1)
    flag = "" if s["err_reliable"] else "  [error bar unreliable: slow mode, trend or too few independent samples]"
    print(f"[OK] {path.name}: {s['value']:.6g} +- {s['err']:.2g} {a.units}, block correlation {s['block_r1']:+.2f}, "
          f"{conv['status']} (drift {100 * conv['drift_rel']:+.2f}%){flag}")


if __name__ == "__main__":
    main()
