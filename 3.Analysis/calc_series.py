#!/usr/bin/env python3
"""Time average of one column of a property record, in the ADEPT2 result format.

Usage: calc_series.py PID PROPERTY --file FILE --col N --units U [--dt-ps 0.1] [--skip 0.1]
                      [--auto-equil] [--tol 0.01] [--scale 1.0] [--outdir .]

Reads  FILE              whitespace-separated numbers, '#' comment lines ignored; --col is 1-based
Writes <PID>_<PROPERTY>.result.json   value, single-run error, convergence status and curve

--skip      fraction of the record dropped from the start (default 0.1)
--auto-equil  choose the start that maximizes the number of independent samples instead
--tol       convergence tolerance as a fraction of the value (default 0.01)
--scale     factor applied to the column (unit conversion)

The error bar is the standard error of 10 block means (see adept_stats.py).
Example, density of the 8 ns NPT run:
    calc_series.py P020001 DENSITY --file ../../EMD/P020001/P020001_npt_properties.dat --col 5 --units g/cm3
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adept_stats as A  # noqa: E402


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

    d = np.loadtxt(a.file, comments="#", ndmin=2)
    if not 1 <= a.col <= d.shape[1]:
        sys.exit(f"[ERROR] --col {a.col} outside 1..{d.shape[1]} in {a.file}")
    x_all = d[:, a.col - 1] * a.scale
    if a.auto_equil:
        t0, _, _ = A.detect_equilibration(x_all)
    else:
        t0 = int(a.skip * x_all.size)
    x = x_all[t0:]
    if x.size < 200:
        sys.exit(f"[ERROR] only {x.size} samples left after dropping {t0}")
    s = A.series_stats(x, dt=a.dt_ps)
    conv = A.series_convergence(x, tol=a.tol)
    details = {k: s[k] for k in ("std", "n_samples", "n_eff", "err_dof", "err_acf", "n_eff_acf", "err_blocking",
                                  "blocking_plateau", "block_r1", "trend_p")}
    details.update(tau_acf_ps=s["tau_acf"], dropped_samples=t0, record_ps=x.size * a.dt_ps, source=str(a.file), column=a.col,
                   start="auto" if a.auto_equil else f"skip {a.skip}")
    path = A.write_result(a.pid, a.prop, s["value"], a.units, err=s["err"], err_method=s["err_method"],
                          err_reliable=s["err_reliable"], convergence=conv,
                          method="time average; standard error of block means", details=details,
                          meta=A.run_meta(), directory=a.outdir)
    flag = "" if s["err_reliable"] else "  [error bar unreliable: slow mode, trend or too few independent samples]"
    print(f"[OK] {path.name}: {s['value']:.6g} +- {s['err']:.2g} {a.units}, block correlation {s['block_r1']:+.2f}, "
          f"{conv['status']} (drift {100 * conv['drift_rel']:+.2f}%){flag}")


if __name__ == "__main__":
    main()
