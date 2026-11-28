#!/usr/bin/env python3
"""Isothermal bulk modulus from the volume fluctuations of the EMD NPT run. No new simulation.

Usage: calc_Kfluct.py PID [--skip 0.1] [--blocks 5] [--short-blocks 20]
       (run in POLYMER_DATA/STRUCTURE/<PID>)

Reads  ../../EMD/<PID>/<PID>_npt_properties.dat   temperature (K), energy, pressure, volume (A^3),
                                                  density; one row every 100 steps of the 8 ns NPT run
Writes <PID>_KFLUCT_result.dat                    K_T = kB <T> <V> / <dV^2>, long windows    [GPa]
       <PID>_KFLUCT_SHORT_result.dat              the same from short windows                [GPa]
       <PID>_kfluct.json                          both values, their block standard errors, the
                                                  window lengths, the whole-record value and the settings

K is reported at two window lengths. The record (after --skip) is cut into equal blocks, K is
computed in each block and the blocks are averaged: 5 blocks (about 1.4 ns each) for the main
value and 20 blocks (about 0.36 ns each) for the short-window value. The volume variance grows
with the window, because slower volume relaxation contributes, so the long-window K is the lower
of the two. Read the difference as a check: a few percent means K no longer depends on the
window; more than that means the glass is still relaxing on the nanosecond scale and the
long-window value is an upper bound on the relaxed bulk modulus.

Neither value depends on the hold time of the strain-step method behind K_MD.csv, which reads
about 1.5 times higher.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

KB = 1.380649e-23          # J/K
A3_TO_M3 = 1.0e-30


def k_fluct(temp, vol):
    return KB * temp.mean() * vol.mean() / vol.var() / A3_TO_M3 / 1.0e9


def k_blocks(d, n):
    kb = np.array([k_fluct(b[:, 0], b[:, 1]) for b in np.array_split(d, n)])
    return float(kb.mean()), float(kb.std(ddof=1) / np.sqrt(n))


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
    drift = float((d[-len(d) // 5:, 1].mean() - d[:len(d) // 5, 1].mean()) / d[:, 1].mean())
    Path(f"{pid}_KFLUCT_result.dat").write_text(f"{k_long:.6g}\n")
    Path(f"{pid}_KFLUCT_SHORT_result.dat").write_text(f"{k_short:.6g}\n")
    with open(f"{pid}_kfluct.json", "w") as fh:
        json.dump(dict(pid=pid, K_fluct_GPa=k_long, block_sem_GPa=e_long, blocks=a.blocks, window_ns=w_long,
                       K_fluct_short_GPa=k_short, short_block_sem_GPa=e_short, short_blocks=a.short_blocks,
                       short_window_ns=w_short, short_minus_long_fraction=diff, whole_record_GPa=k,
                       rows=len(d), skip=a.skip, row_ps=a.row_ps, temperature_K=float(d[:, 0].mean()),
                       volume_A3=float(d[:, 1].mean()), volume_drift_fraction=drift), fh, indent=1)
    print(f"[kfluct] K = {k_long:.3f} +/- {e_long:.3f} GPa from {w_long:.2f} ns windows; "
          f"{k_short:.3f} +/- {e_short:.3f} GPa from {w_short:.2f} ns windows ({100 * diff:+.1f}%); "
          f"whole record {k:.3f}; {len(d)} rows; volume drift first to last fifth {100 * drift:+.2f}%")
    if abs(diff) > 0.05:
        print("[kfluct] NOTE: K depends on the window by more than 5%; the glass is still relaxing and the "
              "long-window value is an upper bound on the relaxed bulk modulus")
    if abs(drift) > 0.005:
        print("[kfluct] WARNING: the volume is still drifting; a drift adds to the variance and lowers K")


if __name__ == "__main__":
    main()
