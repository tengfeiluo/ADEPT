# Verification record 00: common statistics, result files and run configuration

Date: November 28, 2026. Branch `adept2-framework`. Machine: Mac (Python 3, numpy 2.4.4, scipy 1.17.1).
Not yet run inside the OSPool container. Raw output of every check: [test_output_2026-11-28.txt](test_output_2026-11-28.txt)
(121 checks, all pass).

## What was added

| File | Purpose |
|---|---|
| `3.Analysis/adept_stats.py` | single-run error bars, convergence checks, ensemble statistics, result-file format |
| `3.Analysis/calc_series.py` | time average of one column of a record, written as a result file |
| `3.Analysis/collect_results.py` | gathers result files into one table per run and one per ensemble |
| `3.Analysis/make_replicas.py` | expands a SMILES list into N replicas per polymer, with a replica map |
| `Files/config.sh`, `adept2.conf` | engine, force field and charge selection; run settings recorded with every result |
| `tests/test_adept_stats.py`, `tests/test_adept2_tools.py`, `tests/test_config.sh` | the checks below |

The structure step now also writes `<PID>_DENSITY.result.json` and `<PID>_KFLUCT.result.json`.
No existing result file or CSV changed.

## How each part was checked

The test series is the AR(1) process, for which the mean, variance, autocorrelation function,
statistical inefficiency and standard error of the mean are known exactly. Two-time-scale series
are the sum of a fast and a slow AR(1) process; their exact standard error is the sum of the two.

### Single-run error of a time average

| Check | Result | Exact |
|---|---|---|
| Autocorrelation function, rho(1) and rho(10) at phi = 0.9 | 0.9001, 0.3509 | 0.9, 0.3487 |
| Statistical inefficiency, phi = 0, 0.5, 0.9, 0.99 (ratio to exact) | 1.00, 1.00, 1.02, 0.95 | 1 |
| Error bar / true standard error, one time scale (3 cases, 400 to 600 series each) | 0.96 to 0.97 | 0.97 (10 blocks) |
| Fraction of means within 1 error bar of the truth | 0.65 to 0.69 | 0.657 (9 degrees of freedom) |
| Fraction within 2.262 error bars | 0.955 to 0.963 | 0.95 |
| Error bar / true, fast plus weak slow mode, record = 50 to 100 slow times | 0.92 to 0.93 | 1 |
| Same series, autocorrelation-window error / true | 0.49 to 0.59 | 1 |

**Finding.** The first version used the autocorrelation-window error (the common choice). It
passed every one-time-scale test, then gave 8.2e-5 g/cm3 for the density of the PS pilot run where
blocking gave 1.6e-4. Tests with a weak slow mode added showed it reports about one half to one
third of the true error, because the window closes after the fast decay. The default was changed
to the standard error of 10 block means, which is right to within 8% when the slow mode fits in
the record. The autocorrelation value is still written (`err_acf`) for comparison.

### Reliability flag

| Case | Error bar / actual scatter | Marked unreliable |
|---|---|---|
| One time scale, long record | 0.97 | 6 to 7% (false alarms) |
| Short record, 10 independent samples | 0.74 | 100% |
| Strong slow mode, record = 7 slow times | 0.67 | 98% |
| Strong slow mode, record = 2 slow times | 0.36 | 99% |
| Weak slow mode, record = 7 slow times | 0.72 | 21% |
| Weak slow mode, record = 2 slow times | 0.48 | 28% |

**Limitation.** A weak relaxation slower than the blocks is missed three times out of four, and
the error bar is then too small by up to a factor of two. No single-run estimate can see a mode it
has not sampled. The ensemble error bar is the check on this.

### Error of a derived quantity (block jackknife)

Variance of an AR(1) series (the same kind of quantity as a fluctuation formula), 500 series:
mean / exact 1.001; error bar / actual scatter 0.95; fraction within 1 error bar 0.65 to 0.66
(expected 0.66). For a plain mean the jackknife equals the block standard error to 1e-4.
The reliability flag is not computed for derived quantities yet.

### Convergence check

| Case (200 to 500 series) | Result | Expected |
|---|---|---|
| Stationary data called "drifting" (tolerance 0) | 4.4% | 5% |
| Stationary, precise data, tolerance 1%: "converged" | 100% | 100% |
| Mean relaxing by 5% over the record, tolerance 1%: "drifting" | 100% | 100% |
| Fitted drift / exact drift of that relaxation | 1.002 | 1 |
| Noisy record, tolerance 0.1%: "undetermined" | 94.5% | about 95% |

### Equilibration detection

A transient 11 standard deviations high with time constant 2,000 samples: the detected start was
3.1 time constants in (median). The mean after the cut was still off by about 1 error bar (median),
against 0.67 for an unbiased estimate, so a small residual bias remains. Without the cut the bias
was 1.26 (exact 1.25). On stationary data the detected start was 0. `calc_series.py` uses a
fixed 10% skip by default; `--auto-equil` turns the detection on.

### Ensemble statistics

| Check | Result | Exact |
|---|---|---|
| Mean, standard deviation, standard error, 95% half-width of {1, 2, 3, 4, 6} | 3.2, 1.9235, 0.8602, 2.3884 | same |
| Coverage of the 95% interval, 5 runs, 4,000 trials | 0.947 | 0.95 |
| Scatter called "explained" when the single-run errors are right | 0.948 | 0.95 |
| Called "explained" when the single-run errors are 3 times too small | 0.097 | 0.0986 |
| Called "explained" when they are 10 times too small | 0.0005 | 0.0001 |

**Limitation.** With 5 runs the chi-square test misses a threefold underestimate of the
single-run error one time in ten.

### Result files, replica list, collector, configuration

- Result file: value and error survive a write and read unchanged; NaN is stored as null; a file
  with another schema is rejected.
- `make_replicas.py`: names, map and seeds as specified; seeds are reproducible; duplicate PIDs are refused.
- `calc_series.py` on six synthetic runs with known means: each value equals the direct mean;
  all six are within 1.6 error bars of the truth; error bars are 0.77 to 1.36 of the exact standard error.
- `collect_results.py`: ensemble mean, standard deviation, standard error and 95% half-width match a
  direct calculation to 1e-6; replicas with real sample-to-sample differences are reported as not
  explained by the single-run errors (scatter ratio 107); a folder given twice is counted once.
- `Files/config.sh`: 15 cases, including defaults, environment over file, comments and Windows line
  endings, and refusal of OpenMM, unknown engines, force fields, charge schemes, keys and malformed lines.

### Real data (pilot runs with RESP charges, 7.2 ns of NPT after the 10% skip)

| Polymer | Density (g/cm3) | Single-run error | Autocorrelation error | Flag | Convergence |
|---|---|---|---|---|---|
| PS (P020001) | 1.00852 | 0.00023 | 0.00008 | reliable | converged, drift -0.10% |
| PMMA (P040048) | 1.03909 | 0.00027 | 0.00005 | unreliable (block correlation 0.35) | converged at 0.5%, drift +0.15% |

The PMMA density rises through the whole record (1.0373 after the first tenth, 1.0391 at the end),
which is what the flag reports. Fluctuation bulk modulus in the new format: PS 3.05 ± 0.05 GPa,
PMMA 3.91 ± 0.18 GPa, both "undetermined" at a 5% tolerance (the record cannot resolve a 5% drift in K).

## Not done

- No run inside the OSPool container (the ap40 login had expired). The code uses only numpy and scipy.
- The seed in the replica map is recorded but not used: the structure builder draws its own unseeded
  random numbers, so a replica cannot be rebuilt identically. The LAMMPS inputs use fixed seeds.
- No real ensemble has been run through the collector; only synthetic replicas.
- Only density and the fluctuation bulk modulus write result files. The other properties are Phase 2.
- OpenMM and other force fields are named in the configuration but refused.
- The configuration records the force field requested. The builder's automatic fallback to Dreiding
  for elements outside GAFF2 is not yet copied into the result files.
