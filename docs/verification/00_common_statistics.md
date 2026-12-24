# Verification record 00: common statistics, result files and run configuration

Date: November 28, 2026; updated November 29, 2026 (builder seed, force field used, reliability flag
for derived quantities) and December 6, 2026 (fixes after the Phase 1 audit; this revision).
Branch `fix-docs`, code at commit 396e27a. Machine: Mac (macOS 27.2.1, GNU bash 3.2.57, BSD awk
20200816, Python 3.13.12, numpy 2.4.4, scipy 1.17.1, RDKit 2026.03.5).

Raw output of every check: [test_output_2026-12-06.txt](test_output_2026-12-06.txt), 865 checks in
six test files, all pass, plus the helper test of the TC resume. The outputs of the first version
are kept: [test_output_2026-11-29.txt](test_output_2026-11-29.txt) (138 checks) and
[test_output_2026-11-28.txt](test_output_2026-11-28.txt) (121 checks).

**The December 6 tests also pass in the OSPool container** (image `adept-v4.sqsh`, commit 9aacc77,
Python 3.10.20, numpy 2.2.6, scipy 1.15.2, RDKit 2026.03.5, bash 5.2.21, GNU awk 5.4.1): 866 PASS
lines, 0 FAIL, all seven commands exit 0; output in
[test_output_container_2026-12-06.txt](test_output_container_2026-12-06.txt) (the one line more
than on the Mac is a helper line of the TC resume test). The numbers in the tables of this record
are from the Mac runs (Python 3.13, bash 3.2, BSD awk). See "OSPool container runs" below for the
first container run of that day, which exposed a fault in one test.

## What was added

| File | Purpose |
|---|---|
| `3.Analysis/adept_stats.py` | single-run error bars, convergence checks, ensemble statistics, result-file format |
| `3.Analysis/calc_series.py` | time average of one column of a record, written as a result file |
| `3.Analysis/calc_Kfluct.py` | now also writes `<PID>_KFLUCT.result.json` (the older KFLUCT files are unchanged) |
| `3.Analysis/collect_results.py` | gathers result files into one table per run, one per ensemble and a list of skipped files |
| `3.Analysis/make_replicas.py` | expands a SMILES list into N replicas per polymer, with a replica map |
| `Files/config.sh`, `adept2.conf` | engine, force field and charge selection; replica map; run record; frozen run identity |
| `Files/prepare_submit.sh` | run before `condor_submit`: writes `VERSION`, checks the inputs of the submission |
| `Files/backfill_results.sh`, `Files/check_result.py` | result files for finished runs; test whether a result file is usable |
| `1.AmorphousGeneration/apg_meta.py` | builder seed and builder record (force field, charge scheme and seed applied) |
| `1.AmorphousGeneration/apg_charges.py` | QM charges fitted once per polymer and read by its replicas |
| `tests/test_adept_stats.py`, `tests/test_adept2_tools.py`, `tests/test_shared_charges.py`, `tests/test_config.sh`, `tests/test_pipeline_glue.sh`, `tests/test_seed_handoff_mutations.sh` | the checks below |

The structure step writes `<PID>_DENSITY.result.json` and `<PID>_KFLUCT.result.json`.

**Older outputs.** The older KFLUCT files (`<PID>_KFLUCT_result.dat`, `_KFLUCT_SHORT_result.dat`,
`_KFLUCT_FIT_result.dat`, `_kfluct.json`, `_kfluct_window.dat`) and `KFLUCT_MD.csv` were
byte-identical between commit 76f34bb, commit 5f00ec3 and the merged fixes on six synthetic cases
(four records at default options, one of them with a drift, and two sets of other options). A
rewrite of only the result files of a finished run left those files, `KFLUCT_MD.csv` and
`QPEAK_MD.csv` unchanged. Not compared: the structure step with the real `calc_structure.py` on
real snapshots, and real NPT records. One behavior changed: `calc_Kfluct.py` ends with exit status
1 when its ADEPT2 result file holds no finite value or cannot be written (the older files are
written first).

**Reported numbers that changed on December 6.** `value` and `err_single` of a result file did not
change. These did:

| Number | Change |
|---|---|
| `converged`, `drift_err`, `p_value` | the trend test allows for correlated blocks (see "Convergence check") |
| `err_reliable` of KFLUCT | "no" with fewer than 50 independent samples in the record, and "no" whenever the status is "drifting" |
| `details.err_blocking`, `blocking_plateau` | new plateau rule (see "Blocking error") |
| `chi2_red`, `chi2_p` of an ensemble | taken about the weighted mean; single-run errors treated as estimates |
| `n_err_reliable` of an ensemble | no longer counts runs whose status is "drifting" |

## How each part was checked

The test series is the AR(1) process, for which the mean, variance, autocorrelation function,
statistical inefficiency and standard error of the mean are known exactly. Two-time-scale series
are the sum of a fast and a slow AR(1) process; their exact standard error is the sum of the two.

Sources of the numbers below:

- **Test output:** the saved output of December 6, default test seeds. The bands of the rate
  checks are 4 binomial standard deviations wide.
- **Fix work:** measurements made on December 6 while the fixes were written and replayed, with
  scripts that are not in the repository. They were not rerun for this record. Most were made
  before the last three commits (final slow-mode rule of the trend test, wording of the chi-square
  floor, shared QM charges); where that matters it is said.
- **Rerun for this record:** run on the code of this branch for this revision.

### Single-run error of a time average

Test output:

| Check | Result | Exact |
|---|---|---|
| Autocorrelation function, rho(1) and rho(10) at phi = 0.9 | 0.9001, 0.3509 | 0.9, 0.3487 |
| Statistical inefficiency, phi = 0, 0.5, 0.9, 0.99 (ratio to exact) | 1.00, 1.00, 1.02, 0.95 | 1 |
| Error bar / true standard error, one time scale (3 cases, 400 to 600 series each) | 0.96 to 0.97 | 0.97 (10 blocks) |
| rms error bar / actual scatter of the means, same series | 1.04 to 1.08 | 1 |
| Fraction of means within 1 error bar of the truth | 0.65 to 0.69 | 0.657 (9 degrees of freedom) |
| Fraction within 2.262 error bars | 0.955 to 0.963 | 0.95 |
| Error bar / true, fast plus weak slow mode, record = 50 to 100 slow times | 0.92 to 0.93 | 1 |
| Fraction within 2.262 error bars, same series | 0.943 to 0.955 | 0.95 |
| Same series, autocorrelation-window error / true | 0.49 to 0.59 | 1 |

`test_series_pins` (19 checks) compares every number `series_stats` returns with a direct
calculation on one record: block count, degrees of freedom, autocorrelation time, number of
independent samples, autocorrelation error, block correlation and trend p value.

**Finding.** The first version used the autocorrelation-window error (the common choice). It
passed every one-time-scale test, then gave 8.2e-5 g/cm3 for the density of the PS pilot run where
blocking gave 1.6e-4. Tests with a weak slow mode added showed that it reports 0.49 to 0.59 of the
true error, because the window closes after the fast decay. On the two pilot records it was 0.35
and 0.19 of the 10-block error (table "Real data" below). The default was changed to the standard
error of 10 block means, which was within 8% of the truth in the two tests where the slow mode
fits in the record 50 to 100 times. The autocorrelation value is still written (`err_acf`) for
comparison. The 1.6e-4 came from the first version of the blocking error, which was itself biased
low (next section); it was not recomputed.

### Blocking error (`details.err_blocking`)

The blocking error is a detail field. The reported error is the 10-block one.

The first version reported a plateau of the blocking curve in almost every record and was biased
low for correlated series. Since December 6 a plateau is reported only at a level where the block
means are no longer correlated (upper 95% bound of their lag-1 correlation below 0.1) and no later
level lies above it by more than twice the sum of the two uncertainties. Without a plateau the largest
value of the curve is returned and `blocking_plateau` is false: the value is then a lower bound.

Fix work (1,000 AR(1) series per case; g is the statistical inefficiency):

| N | g | N/g | Before: error / exact, plateau reported | After: error / exact, plateau reported |
|---|---|---|---|---|
| 8,000 | 1 | 8,000 | 0.994, 0.97 | 1.000, 1.00 |
| 8,000 | 10 | 800 | 0.933, 0.99 | 1.027, 0.00 |
| 8,000 | 80 | 100 | 0.825, 0.99 | 0.923, 0.00 |
| 8,000 | 320 | 25 | 0.655, 0.37 | 0.695, 0.00 |
| 72,000 | 10 | 7,200 | 0.971, 0.98 | 0.988, 0.90 |
| 72,000 | 100 | 720 | 0.939, 0.98 | 1.069, 0.04 |
| 72,000 | 400 | 180 | 0.874, 1.00 | 1.013, 0.00 |
| 72,000 | 1,600 | 45 | 0.770, 1.00 | 0.919, 0.00 |

Test output: white noise, plateau reported in 0.99 of records, error / exact 1.004; 100
independent samples, plateau reported in 0 of 300 records, largest value / exact 0.92; 7,200
independent samples, plateau reported in 0.80 of records, error at the plateau / exact 0.965.

**Partly fixed.** The false plateau is gone. The value is still too small for long correlation
times: 0.70 of the truth at 25 independent samples and 0.92 at 45 to 100. A second replay of four
such cases found the error still 8 to 30% low and no plateau reported in any of them. In the rare
case that a plateau was reported at N/g = 720 (4% of records) the value was 0.90 of the truth,
with a coverage of 0.83. With fewer than a few thousand independent samples, read `err_blocking`
as a lower bound.

### Reliability flag

The error bar is marked unreliable when any of three criteria fails: fewer than 50 independent
samples by the autocorrelation count, neighboring block means correlated (lag-1 correlation above
0.3 on 40 blocks), or a significant trend through the 10 block means (p below 0.05).

Test output:

| Case | Error bar / actual scatter | Marked unreliable |
|---|---|---|
| One time scale, long record | 0.97 | 6 to 7% (false alarms) |
| Short record, 10 independent samples | 0.73 | 99.8% (1 of 600 marked reliable) |
| Strong slow mode, record = 7 slow times | 0.67 | 98% |
| Strong slow mode, record = 2 slow times | 0.36 | 99% |
| Weak slow mode, record = 7 slow times | 0.72 | 21% |
| Weak slow mode, record = 2 slow times | 0.48 | 28% |

In the first version two of the three criteria could be deleted without any check failing. Each
criterion now has its own checks (`test_reliability_criteria`, 42 checks): series built by hand so
that exactly one criterion decides the flag, on both sides of its threshold. The short-record row
above does not test the count of independent samples: with that criterion removed the row still
passed, because the block-correlation criterion marks the same records.

**Limitation (not fixed; the code is unchanged).** A weak relaxation slower than the blocks is
mostly missed, and there is no upper limit on how far the error bar is then too small. The first
version of this record said "up to a factor of two", which held only for the two rows above.
Fix work, 400 series per case, the slow mode as a fraction of the record length:

| Slow-mode time / record length | 0.07 | 0.28 | 1 | 3 | 10 |
|---|---|---|---|---|---|
| Weak mode: error bar / actual scatter | 0.82 | 0.53 | 0.34 | 0.31 | 0.25 |
| Weak mode: marked unreliable | 0.27 | 0.28 | 0.19 | 0.13 | 0.10 |
| Strong mode: error bar / actual scatter | 0.65 | 0.35 | 0.18 | 0.11 | 0.08 |
| Strong mode: marked unreliable | 0.98 | 0.98 | 0.90 | 0.70 | 0.45 |

A strong mode 10 times longer than the record is flagged in only 0.45 of the records, and the
error bar is then 0.08 of the actual scatter. No single-run estimate can see a mode it has not
sampled. The ensemble error bar is the check on this.

### Error of a derived quantity (block jackknife)

Variance of an AR(1) series (the same kind of quantity as a fluctuation formula), 500 series:
mean / exact 0.999; error bar / actual scatter 0.99; fraction within 1 error bar 0.68
(expected 0.66). For a plain mean the jackknife equals the block standard error to 1e-4, and for
the square of a mean the jackknife bias estimate equals the squared block standard error.

**Reliability flag for a derived quantity** (`function_reliability`, added November 29, extended
December 6). The quantity is evaluated on 40 consecutive blocks; the flag is raised when
neighboring block values are correlated (lag-1 correlation above 0.3) or the 10 block values show
a significant trend. Since December 6 it is also raised when the record holds fewer than 50
independent samples: `record_n_eff` counts them (N/g) in every column of the record and in its
squared deviations, and the smallest count is stored as `n_eff_min`. The first version had no such
test and passed short records. Test quantity: the variance of noise whose amplitude carries a slow
mode, 300 to 500 series.

| Case (test output) | Error bar / actual scatter | Marked unreliable |
|---|---|---|
| Stationary (AR(1) variance) | 0.99 | 6% (false alarms) |
| Slow mode in the variance, 2 flag blocks long | 0.71 | 99% |
| Slow mode longer than the record | 0.11 | 100% |
| Weak slow mode longer than the record | 0.18 | 37% |
| 10 independent samples (N 2,000, correlation time 100) | 0.80 | 100% |
| 20 independent samples (N 4,000, correlation time 100) | 0.89 | 98% |

Fix work, variance of AR(1), fraction marked reliable before and after: N 2,000 with correlation
time 100: 0.93 and 0.00; N 4,000 with 100: 0.92 and 0.02; N 400 with 20: 0.93 and 0.00; N 72,000
with 3,600: 0.91 and 0.00. Records with many independent samples were unchanged (0.92 to 0.94).

**Limitations.** As for a plain mean, a weak mode slower than the record is mostly missed (63% of
the time here) and the error bar is then far too small. Only the ensemble error bar catches it.
The count of independent samples uses the columns and their squared deviations, not the quantity
itself: a quantity that depends on a slow cross-correlation between two columns is not covered.

### Convergence check

A straight line is fitted through the block values (10 for a time average). "drifting": the drift
is significant and larger than the tolerance. "converged": the drift and its 95% uncertainty fit
inside the tolerance. "undetermined": everything else, with the reason in `convergence.reason`.

Since December 6 the uncertainty of the drift allows for correlated blocks: the lag-1 correlation
of the scatter around the line is measured on 4 times finer blocks, and the least-squares error is
enlarged by the factor that an AR(1) process with that correlation gives (`corr_factor`). When the
correlation is above 0.4 the record holds a mode as slow as its blocks (`slow_mode`) and the rule is:

- "drifting" only if |drift| minus t times the plain least-squares error exceeds a nonzero tolerance;
- "converged" only if |drift| plus t times the error enlarged by the largest correlation factor
  (the AR(1) factor at correlation 0.95; 2.83 for 10 blocks of 4 finer values) is inside the tolerance;
- otherwise "undetermined", with the reason.

Identical block values give "converged" with drift 0 and a reason that says so; a block value that
is not a finite number gives "undetermined" with a reason.

Test output:

| Case (200 to 1,500 series per case) | Result | Expected |
|---|---|---|
| Stationary data called "drifting" (tolerance 0) | 5.2% | 5% |
| Stationary, precise data, tolerance 1%: "converged" | 100% | 100% |
| Mean relaxing by 5% over the record, tolerance 1%: "drifting" | 100% | 100% |
| Fitted drift / exact drift of that relaxation | 1.004 | 1 |
| Noisy record, tolerance 0.1%: "undetermined" | 95.6% | about 95% |
| Slow mode of 1 and 3 blocks, stationary: "drifting" (tolerance 0) | 1.7%, 3.3% | at most 8% |
| Same records, drift equal to the tolerance: "converged" | 0.7%, 1.7% | at most 5% |
| Same records, drift 3 times the tolerance: "drifting" | 99%, 100% | close to 100% |
| Fast noise only: `slow_mode` set | 0 of 300 | close to 0 |
| 20 block values correlated by 0.6, no finer values: "drifting" (tolerance 0) | 15.8% | nominal 5% (30% without the correction) |

**Records with a slow mode.** Test bed: 72,000 samples, value 1, fast noise (correlation time 10
samples, standard deviation 0.004) plus a slow AR(1) mode of standard deviation 0.002, tolerance
0.5%, 3,000 records per case. "Old" is the first version (fix work); "new" is the final rule
(rerun for this record; other records than the old row, so differences below about 0.01 are noise).

| Slow-mode time, in blocks | 0 | 0.5 | 1 | 3 | 10 | 30 |
|---|---|---|---|---|---|---|
| `slow_mode` set (new) | 0.002 | 0.898 | 0.968 | 0.955 | 0.783 | 0.389 |
| Stationary, "drifting" at tolerance 0: old | 0.052 | 0.117 | 0.207 | 0.393 | 0.505 | 0.530 |
| Stationary, "drifting" at tolerance 0: new | 0.055 | 0.024 | 0.015 | 0.025 | 0.137 | 0.346 |
| Drift = tolerance, "converged": old | 0.025 | 0.054 | 0.107 | 0.180 | 0.247 | 0.276 |
| Drift = tolerance, "converged": new | 0.036 | 0.012 | 0.008 | 0.021 | 0.091 | 0.176 |
| Drift = 1.5 tolerance, "converged": old | 0.000 | 0.003 | 0.009 | 0.042 | 0.039 | 0.007 |
| Drift = 1.5 tolerance, "converged": new | 0.000 | 0.000 | 0.001 | 0.005 | 0.015 | 0.008 |
| Drift = 3 tolerance, "drifting": old | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| Drift = 3 tolerance, "drifting": new | 1.000 | 0.999 | 0.995 | 0.993 | 0.999 | 1.000 |
| Stationary, "converged" at tolerance 0.5%: old | 1.000 | 0.660 | 0.534 | 0.598 | 0.855 | 0.992 |
| Stationary, "converged" at tolerance 0.5%: new | 1.000 | 0.087 | 0.028 | 0.068 | 0.360 | 0.833 |
| Stationary, "drifting" at tolerance 0.5%: old | 0.000 | 0.007 | 0.032 | 0.081 | 0.022 | 0.000 |
| Stationary, "drifting" at tolerance 0.5%: new | 0.000 | 0.001 | 0.003 | 0.013 | 0.008 | 0.000 |

(In the first column, 0.036 against 0.025 is a difference of about 2.5 combined binomial standard
deviations; a separate run of 6,000 records without a slow mode gave 0.027.)

Further simulations of the final rule (fix work; 10 blocks, tolerance 1% of the mean, stationary
block values whose neighbors are correlated by about 0.5 and 0.8):

| Scatter of the block values, % of the mean | Result |
|---|---|
| 0.05 | every record "converged" |
| 0.3 | 8% and 15% "converged", the rest "undetermined" |
| 1 | 6% and 13% "drifting" (nominal 5%) |
| 5 | 16% and 34% "drifting" (nominal 5%) |

A real linear drift of 3% over the record was called "drifting" in all 3,000 records, and an
exponential relaxation of 3% amplitude with a time constant of a quarter of the record in 94%. A
real drift of 1.5 times the tolerance with correlated noise was called "converged" in at most 0.6%
of records; at 1.1 times the tolerance in at most 5.6%.

The shipped relaxation cases, fraction called "drifting" before and after the correction for
correlated blocks (fix work, 1,000 records): relaxation of 5%: 1.000 and 1.000; 3%: 1.000 and
0.998; 2%: 0.998 and 0.937; 1.5%: 0.778 and 0.767.

**Partly fixed. What remains:**

- A mode slower than the record looks like a straight line, and one record cannot tell it from a
  drift. With a slow mode of 10 and 30 blocks (1 and 3 record lengths), 14% and 35% of stationary
  records are still called "drifting" at tolerance 0, and a drift equal to the tolerance is called
  "converged" in 9% and 18% (target 5%).
- When the scatter of correlated block values is as large as the tolerance or larger, stationary
  records are called "drifting" more often than the nominal 5% (table above: up to 34%).
- A weak slow mode is mostly not seen. With a slow mode of standard deviation 0.0005 on the same
  test bed (rerun for this record), `slow_mode` was set in 0.6% to 29% of records, 8% to 30% of
  stationary records were called "drifting" at tolerance 0 and a drift equal to the tolerance was
  called "converged" in 4% to 15%, for slow-mode times of 0.5 to 30 blocks.
- Many good records are "undetermined" at a tight tolerance: with a slow mode of 0.5 to 3 blocks,
  3% to 9% of stationary records are called "converged" at 0.5% (53% to 66% before). This is the
  honest answer, and it makes many glass density records read "undetermined" (see the real ensemble).
- `calc_Kfluct.py` passes finer windows only when each holds at least 200 rows (the 7.2 ns records
  of the pipeline are long enough). Without them the correlation is taken from the block values
  alone, which corrects only part of the effect (15.8% against a nominal 5% in the last row of the
  test table).
- "Converged" means no drift inside one run. It says nothing about agreement between replicas.

### Equilibration detection

`calc_series.py` uses a fixed 10% skip by default; `--auto-equil` turns the detection on.

Since December 6 a start later than 0 is accepted only when the mean of the dropped part differs
from the mean of the kept part by more than 5 standard errors. The first version took the start
that gives the largest number of independent samples in the rest; on stationary records with long
correlation it cut data that should have stayed, and the error bar of the kept part came out too small.

Test output. A transient 11 standard deviations high with time constant 2,000 samples: the
detected start was 3.1 time constants in (median). The mean after the cut was off by 0.84 error
bars (median), against 0.70 for an unbiased estimate with a 9-degree-of-freedom error bar (the
test label prints 0.67, the value for an exactly known error), so a small residual bias remains.
A transient of 20 standard deviations on a record of 20 independent samples was cut in all 80
records. Stationary records of 50 and 25 independent samples: 0.7% cut in both cases.

Fix work (AR(1), N 6,000, 1,000 series), fraction of stationary records with a cut:

| Independent samples | 200 | 100 | 50 | 25 |
|---|---|---|---|---|
| Before | 0.238 | 0.348 | 0.419 | 0.540 |
| After | 0.000 | 0.001 | 0.003 | 0.020 |

At 10 independent samples 7% are still cut. Transients of 2, 5 and 11 standard deviations (N
20,000) are cut as before.

**Limitation.** The detection now misses small transients more often. A transient of 1 standard
deviation of the data (time constant 1,000, N 20,000) was cut in 0.30 of records (0.92 before) and
left a bias of 1.15 standard deviations of the mean (0.71 before; 0.15 with the fixed 10% skip).
A second replay found, for a 1 standard deviation transient at 100 independent samples, a bias of
0.44 standard deviations of the mean (0.12 before; 0.02 with the fixed skip), and for a transient
2.3 exp(-t/1000) no cut in 70% of records (9% before) with a bias of 1.14 in the same units (0.81
before; 0.32 with the fixed skip). The fixed skip remains the safer default.

### Ensemble statistics

`mean`, `std`, `sem` and `ci95` belong to the plain mean of the runs. `chi2_red` and `chi2_p` ask
whether the scatter between runs is explained by the single-run errors. Two things changed on
December 6:

- The chi-square is taken about the inverse-variance weighted mean (`weighted_mean`), which is
  what n - 1 degrees of freedom assume. About the plain mean the test rejected up to 64% of
  ensembles in which nothing was wrong, when the single-run errors differed between runs.
- Single-run errors are estimates from a few blocks (`err_dof`: 9 for a time average, 4 for
  KFLUCT). With `err_dof` the p value comes from a parametric bootstrap: 20,000 simulated
  ensembles from a fixed seed, in which every single-run error is redrawn with its degrees of
  freedom. Treating such errors as exact rejected 13% (9 degrees of freedom) and 20% (4) of good
  ensembles in the test output. `chi2_red_expected` is the value to compare `chi2_red` with.

Test output:

| Check | Result | Exact |
|---|---|---|
| Mean, standard deviation, standard error, 95% half-width of {1, 2, 3, 4, 6} | 3.2, 1.9235, 0.8602, 2.3884 | same |
| Coverage of the 95% interval, 5 runs, 20,000 trials | 0.951 | 0.95 |
| Scatter called "explained" when the single-run errors are right (4,000 trials) | 0.948 | 0.95 |
| Called "explained" when the single-run errors are 3 times too small (4,000 trials) | 0.0968 | 0.0985 |
| Called "explained" when they are 10 times too small (20,000 trials) | 0.00125 | 0.0011 |
| Exact errors that differ tenfold between runs: "not explained" when nothing is wrong | 0.053 | 0.05 |
| Errors with 9 degrees of freedom, tenfold range: "not explained" when nothing is wrong | 0.047 | 0.05 |
| Errors with 4 degrees of freedom, tenfold range: "not explained" when nothing is wrong | 0.049 | 0.05 |
| Equal errors with 4 degrees of freedom: "not explained" when nothing is wrong | 0.046 | 0.05 |
| 4 degrees of freedom, scatter 3 times the single-run error: "not explained" | 0.816 | |
| p for one fixed input, the same on every call | 0.0939 | |

The first version of this record gave 0.0986 and 0.0001 as the exact values of rows 4 and 5; the
correct values are 0.0985 and 0.0011.

Fix work: over 42 cases (21 error patterns, n = 3, 5, 10 runs) the rate of "not explained" when
nothing is wrong was 0.038 to 0.060 with `err_dof` (0.098 to 0.724 in the first version). Power
with 5 runs, true scatter 2 and 3 times the single-run error: exact errors 0.675 and 0.901; 9
degrees of freedom 0.601 and 0.861; 4 degrees of freedom 0.490 and 0.795.

**Limitations.**

- With 5 runs and errors from 4 degrees of freedom the test misses a twofold underestimate of the
  single-run error half the time and a threefold one in one case out of five.
- With `err_dof` the p value cannot be below 1/20001. When no simulated ensemble reaches the
  observed chi-square, `chi2_p` is 4.99975e-05 and `chi2_p_method` ends with "no draw reached the
  observed chi-square, so chi2_p is an upper bound (p < 5e-05)". Read such a value as "below 5e-05".
- The p value changes a little with the seed of the draws (standard deviation 0.0014 at p = 0.06
  and 0.0045 at p = 0.62) and, for a direct caller of `ensemble_stats`, with the order of the runs
  (0.4721 against 0.4659 in one case). The collector passes the runs in PID order, so its tables
  do not depend on the order in which files are found.
- Without `err_dof` the errors are still taken as exact (11% and 19% false alarms at a nominal 5%
  in a replay) and `chi2_p_method` says so. The collector passes `err_dof`.
- The reported `mean` is the plain mean, and the chi-square refers to the weighted mean. Both are
  in the table.

### Fluctuation bulk modulus result file (`<PID>_KFLUCT.result.json`)

The value is the mean of K in 5 windows of about 1.4 ns, and the error is the standard error of
the 5 values (4 degrees of freedom). Both are the numbers of the older `<PID>_KFLUCT_result.dat`.
The alternative, K of the whole record with a jackknife error over 10 blocks, is written to
`details` (`K_whole_GPa`, `K_whole_err_GPa`) together with `window_dependence_sigma`. The
5-window value was kept because the two tie on average and it changes no published number.

Fix work (400 records per case, 7.2 ns, true K 3 GPa): fraction of records whose nominal 68% and
95% intervals cover the true K.

| Case | 5 windows (t, 4) | Whole record, jackknife (t, 9) |
|---|---|---|
| One fast time scale (1 ps) | 0.693, 0.950 | 0.703, 0.958 |
| 20% of the volume variance in a 20 ps mode | 0.630, 0.945 | 0.667, 0.940 |
| Same, 100 ps mode | 0.468, 0.860 | 0.645, 0.907 |
| Same, 500 ps mode | 0.090, 0.385 | 0.470, 0.780 |
| Volume drift of 0.2% | 0.672, 0.943 | 0.565, 0.910 |
| Volume drift of 0.5% | 0.670, 0.953 | 0.005, 0.185 |
| Mean over nine cases | 0.565, 0.864 | 0.561, 0.833 |

Test output (records of 3.6 ns). One time scale: coverage 0.682 and 0.950, rms error / actual
scatter 1.034, mean K / true K 1.006. With a slow mode: rms error / actual scatter 0.971, the 68%
interval covers the mean 5-window K in 0.667 of records, mean K / true K 1.060, and the 68% and 95%
intervals cover the true K in 0.398 and 0.780 of records.

- **Flag.** The error bar is marked reliable only when the block criteria pass, the status is not
  "drifting" and the error is finite. In the first version a result could say "drifting" and
  "error bar reliable" at once (K rising 15%: 6.5% of records; after the fix 0). Test output: with
  K rising 20%, 74 of 120 records are "drifting" and none of them is marked reliable.
- **Status.** Trend of K through the 20 short windows, tolerance 5%. Fix work, before the final
  slow-mode rule: stationary records called "drifting" 3% to 7%; K rising 15%: 71% "drifting";
  25%: 98.5%; 50%: 100%; "converged" never, because 20 windows do not resolve 5%.
- **Convergence curve.** The mean of the short-window K values inside the first fraction f of the
  record, so only elapsed time changes along the curve. The first version shrank the window with
  f, and the curve fell on stationary data: first point minus last point +15.8% of K before, +0.1%
  after (fix work, 100 ps mode). Test output: -2.55% of K, within its noise (4 standard deviations
  = 3.29%); the earlier construction gives +17.9% on the same records.

**Limitations.**

- The error bar is the error of "K of a 1.4 ns window", not of the long-time K. With a slow
  volume mode the window value lies above the long-time K (mean K / true K 1.033 with a 100 ps
  mode and 1.113 with a 500 ps mode on 7.2 ns records) and the intervals do not cover the true K
  (table). The file says so in `method` and `details`, and the number is not corrected.
- A record that drifts but is called "undetermined" can still be marked reliable.
- The flat convergence curve sits at the K of the short window, about 9% above the true K in the
  test case with a 100 ps mode. The curve shows drift in time, not the window dependence.
- `details.source` is an absolute path when the result file is rewritten alone and a relative
  path in the full structure step. The absolute form puts a machine path into the result file.
- KFLUCT result files written by the first version hold no `record_ps`, so the collector cannot
  compare their record lengths.

### Result files, replica list, collector, configuration

- **Result file** (`test_result_file`, `test_result_valid_and_errors`, `test_result_meta`, 69
  checks). Value and error survive a write and read unchanged. A value that is not finite is
  stored as `null` with `"valid": false`, in strict JSON. `err_dof` is stored at the top level.
  `read_result` raises a one-line `ValueError` naming the file for 20 kinds of unusable content
  (not JSON, empty, wrong types, missing `pid`, `property` or `value`, bad `err_dof`, and so on);
  a missing file is an `OSError`. Files of the first version (no `valid`, no `err_dof`) are read.
- **Run labels.** The run record is used only when its `pid` equals the PID as text (the record of
  PID 12 is not used for PID 0012). `meta_source` is `env`, `found` or `none`; with `none` every
  label is empty and one WARNING line goes to standard error. The builder record adds
  `force_field_used`, `seed_applied` and `charge_method_applied`; a builder record that names
  another PID is not used. A run record made by hand without a `pid` key is used as given.
- **`make_replicas.py`** (22 checks). Names, map and seeds as specified; seeds are a fixed function
  of base PID and replica number; a rerun writes the same two files. Refused with a one-line
  message and nothing written: a row without a SMILES, a duplicate PID, a list that is already
  expanded, an output equal to the input, an existing `SMILES.csv` that is not a replica list,
  N below 1.
- **`calc_series.py`** on six synthetic runs with known means: each value equals the direct mean;
  the error is the 10-block error of `adept_stats` for the kept rows, with `err_dof` 9; all six
  values are within 2.8 error bars of the truth; error bars are 0.71 to 1.00 times the exact
  standard error; autocorrelation time 0.93 ps (exact 0.95). `--skip` outside [0, 1) is refused
  (the first version accepted -0.1 and analyzed the wrong end of the record). A NaN or inf in the
  kept rows gives `[FAIL]`, exit status 1 and a result file with `"valid": false` (the first
  version printed `[OK] ... nan +- nan` with exit status 0). A failed run leaves no result file of
  an earlier run behind. The DENSITY file names the file, column and rows it averaged and says
  that it is not the eq2 density (next section).
- **`collect_results.py`**. Ensemble mean, standard deviation, standard error and 95% half-width
  equal a direct calculation to the 8 digits of the table; `chi2_red`, `chi2_p`, `weighted_mean`
  and `chi2_red_expected` equal `ensemble_stats` with the per-run `err_dof`. Replicas with real
  sample-to-sample differences are reported as not explained (scatter ratio 137, p below 5e-05);
  an ensemble with matching scatter gives p = 0.255 (0.216 with the errors taken as exact). Rules
  checked, each against values written out in the test:
  - runs are averaged only within one base polymer, property, engine, force field used, charge
    method, applied charge scheme and units; runs without labels form their own group;
  - the same run in two files: identical copies are counted once with a WARNING; copies that
    disagree stop the collector unless `--allow-duplicates` is given (newest file by modification time);
  - a run with `"valid": false` is listed, left out of the mean and counted in `n_invalid`;
  - with a replica map, n + n_invalid + n_missing + n_elsewhere = n_expected for every group;
  - `n_err_reliable` counts reliable and not drifting; `n_converged` counts only "converged";
  - unusable files are skipped with a WARNING and listed in `ADEPT2_skipped.csv`;
  - WARNING for a missing ROOT, missing replicas, a PID not in the map, a seed the builder did not
    confirm, and record lengths that differ by more than 10% inside a group (still averaged);
  - the replica map is read as `Files/config.sh` reads it (columns by name, PIDs as exact text,
    a PID listed twice with different values refused, a map without header refused);
  - `--strict` gives exit status 2 when any WARNING was printed.
- **Full chain** through the real command lines: `make_replicas.py`, run record written by
  `Files/config.sh`, builder record written by `apg_meta.py`, `calc_series.py`, `calc_Kfluct.py`,
  `collect_results.py`, on five replicas with one Dreiding fallback, one NaN density record, one
  duplicated folder and one missing replica. Result: 8 run rows, 4 ensemble rows, 2 skipped
  copies, exactly the seven expected warnings; the DENSITY group of GAFF2 has n 2, n_invalid 1,
  n_expected 5, n_missing 1, n_elsewhere 1. The NPT records are synthetic.
- **`Files/config.sh`** (`tests/test_config.sh`, 97 checks; 15 in the first version): defaults,
  environment over file, comments and Windows line endings; refusal of OpenMM, unknown engines,
  force fields, charge schemes, keys and malformed lines; repeated key (last line wins, with a
  WARNING), quoted values, empty values; replica map by column name with exact-text PIDs; seed
  rules; code commit from `VERSION`; frozen run identity.

**Limitations.**

- The collector exits with status 0 when it prints WARNINGs, unless `--strict` is given.
- "Newest" for `--allow-duplicates` is the file modification time, which a copy can change.
- Units are compared as text: `g/cm3` and `g/cc` would be two groups (with a WARNING).
- Result files written before the builder recorded `charge_method_applied` have that field blank
  and form a group of their own, apart from runs built with the current code. Rewriting their
  result files does not fill it in, because their builder records do not hold it. To average old
  and new runs of one polymer, the blank must be declared equal to a scheme; no option for that
  exists.
- `code_commit` in a result file is the commit of the build. `Files/backfill_results.sh` run later
  with newer code leaves no trace of the newer analysis code in the result file.
- The replica-map rules exist twice, in awk (`Files/config.sh`) and in Python (collector). They
  agreed on every case tried; only tests keep them in step.
- `read_result` raises `FileNotFoundError` for a missing file, not `ValueError`.

### Two densities

A PID has two densities. `RHO_MD.csv` holds the eq2 density of `calc_density.py` (last 25% of
`<PID>_density.dat`). The ADEPT2 DENSITY result is the time average of the density column of the
EMD NPT record after the first 10%. They come from different stretches of the simulation and need
not agree. Neither number changed; the result file now says in `method` and `details.note` which
one it is. The older tables are not relabeled.

### Seed hand-off, run identity and submit inputs (added December 6)

`tests/test_pipeline_glue.sh` (135 checks) runs `run_adept.sh` and `Files/*.sh` end to end with
the real builder scripts (`APG_gas.py`, `APG_qm.py`, `APG_resp.py`), with stand-ins for pysimm,
RDKit and Psi4 (`tests/builder_fakes`) and a synthetic NPT record. No test of the first version
ran this path.

| Part (checks) | What is checked | Checks that fail on the first version (fix work) |
|---|---|---|
| builder (13) | applied charge scheme and seed in the builder record | 9 of 13 |
| handoff (9) | the seed of the replica map reaches the builder; `P1R1` is not matched by `P1R10` | |
| restart (33) | a built structure keeps its identity: other settings stop with exit status 3 | 22 of 32 (counted when the part had 32 checks) |
| results (25) | no stale result file; an unusable result keeps the structure step open | 13 of 25 |
| backfill (10) | result files for a finished data set; older files untouched | 9 of 10 |
| entry (6) | `Files/files.sh` sourced without `run_adept.sh` (legacy and container entry) | 5 of 6 |
| submit (32) | a sandbox built from `transfer_input_files` of the shipped submit files | 30 of 32 |
| emd (3) | `emd_total_steps` in the run record | |
| pid (4) | PIDs that look like numbers (`0012` and `12`) keep their own rows | 4 of 4 |

`tests/test_seed_handoff_mutations.sh` (9 checks) breaks the seed hand-off in a scratch copy in
four ways and requires the tests to report each: the seed is not exported (8 failed checks), the
map is searched by the start of the PID (8), nothing writes the run record (7), the builders do not
apply the seed (9, with a failing check for each of the three builder scripts). All four passed
the tests of the first version.

What the changes do, in short (details in the README): once a structure is built its base polymer,
replica, seed, engine, force field and charge method are fixed, and a later start with other values
stops with exit status 3 unless `ADEPT_META_MISMATCH=keep` is set; the submit files transfer
`adept2.conf`, `replicas.csv` and `VERSION`; `Files/prepare_submit.sh` writes `VERSION` and checks
the submission; the structure step counts as done only when both result files are usable.

**Limitations.**

- All of this ran with stand-ins for pysimm, RDKit and Psi4, on macOS bash 3.2 and BSD awk only.
  What real pysimm does with the seeded generator is not tested here.
- `condor_submit` was not run. The sandbox is a copy built from the transfer list.
- Exit status 3 is not a checkpoint. Under HTCondor the job leaves the queue as a finished job
  (the submit files have no `on_exit_hold`); the message is only in the job's standard output.
- A structure that has no run record (built before the record existed) cannot be checked. The
  labels of the current start are recorded with `"record_written": "after_build"`, an empty
  `code_commit` and a WARNING.
- A build with zero charges after a fallback counts as `GASTEIGER` for the identity check. Only
  the collector separates it, through `charge_method_applied`.
- `VERSION` is read before Git is asked. A `VERSION` left from an earlier preparation labels later
  runs with an old commit; nothing enforces a new run of `Files/prepare_submit.sh`.
- A failed result producer still lets the job end with exit status 0. The step is tried again
  only when that task starts again.
- Engine and force field can only be `lammps` and `gaff2` today, so those two fields of the
  identity check could not be exercised with a second legal value.
- `legacy/submit_sge.sh` and `container/run_adept_container.sh` were not run; the test sources
  `Files/files.sh` the way they do.

### Shared QM charges per polymer (added December 6)

In the build test of December 6, 2026, two RESP fits of the same repeat unit differed by about
0.04 e on backbone atoms. Replicas that each fit their own charges would differ in the force
field, not only in the starting structure. `apg_charges.py` lets the charges be fitted once per
polymer and read by the replicas (`ADEPT_CHARGES_FROM`; usage in the README).

`tests/test_shared_charges.py` (63 checks) runs the real `APG_qm.py` with the stand-ins:

- the charge file survives a write and read bit for bit; a file with another SMILES text, charge
  scheme, atom count or element at one atom is refused, as are a wrong schema, a missing key,
  charges that do not sum to zero and a broken file;
- a build without `ADEPT_CHARGES_FROM` fits and writes `<PID>_monomer_charges.json`; two separate
  fits give different charges (the stand-in imitates this);
- three replicas built from the collected file carry exactly the charges of the fit, run no QM
  fit, and still build with their own seeds (their structure files differ);
- the builder record says `charge_source` `fit` or `file`, and for `file` the path, the SHA-256
  hash and the fitting PID;
- a file that was asked for and is missing or does not match stops the build, with no new fit and
  no SUCCESS marker;
- `collect` leaves out copies of charges that were read, refuses two different fits of one
  polymer and does not overwrite a different file;
- `APG_gas.py` ignores `ADEPT_CHARGES_FROM`.

**Limitations.**

- The checks above use stand-ins. The real builder (RDKit, pysimm, Psi4) was run with shared
  charges in the OSPool container for two small polymers only (see "OSPool container runs",
  December 6). It has not been used in a production run or for a large repeat unit.
- `charge_source` and the file hash are in the builder record only. They are not copied into
  result files, and the collector does not check that all replicas of a group used the same file.
- `collect` names each file after the PID that ran the fit, and a replica looks for the file of
  its base PID first, then for its own PID. The fit build must therefore run under the base PID.
  A fit run under a replica PID is not found by the other replicas: their builds stop (no silent
  new fit).
- `Files/prepare_submit.sh` does not check `ADEPT_CHARGES_FROM`, and the shipped submit files do
  not transfer a charges folder.

### How well the tests catch deliberate errors

Fix work, on the code and tests before the last three commits; the harness is not in the repository.

| Test file | First version | December 6 |
|---|---|---|
| `tests/test_adept_stats.py`: deliberate bugs in `adept_stats.py` | 19 of 43 caught | 100 of 102 caught |
| of these, in `series_stats` | 5 of 15 | 16 of 17 |
| `tests/test_adept2_tools.py`: the reviewers' 19 collector bugs | 6 of 19 (the reviewer counted 7) | 19 of 19 |
| all bugs written for the calculators, collector and replica tool | | 111 of 111 |

- The two survivors of the 102 have no effect on any output (a record whose autocorrelation window
  is not found already fails the count of independent samples).
- 92 of the 111 were written by the author of those tests, so 100% is an upper estimate.
- **One real survivor.** A second replay found a change that no check detects: the FFT length of
  the autocorrelation function set to n - 1 instead of 2n - 1 (wrap-around). Not fixed.
- The six checks of the first version that only exercised the test's own generator are now
  `[info]` lines or were replaced by checks of the code.

**Test seeds.** `ADEPT_TEST_SEED` moves every random generator of the two Python tests. Fix work:
20 of 20 seed values passed for both files (2 of 20 and 3 of 20 failed in the first version). The
chance of a false failure of the statistics test per run was estimated at 0.9% to 3.7%; 20
passes of 20 bound it only below about 14%. Rerun for this record on the final code: seeds 1 to 5
pass for both files.

**Bands that were loosened.** To stop seed-dependent failures, existing checks were widened to 4
standard deviations of their own sampling noise. The old ranges failed for seeds 1 and 12 on
unchanged code. Whether to keep the wider ranges is an open decision:

| Check | Before | Now |
|---|---|---|
| Error bar / true standard error | [0.93, 1.03] | [0.915, 1.03] |
| Coverage of 1 error bar | [0.6, 0.72] | [0.5795, 0.7345] |
| Coverage of 2.262 error bars | [0.92, 0.975] | [0.9144, 0.9856] |
| Coverage with a slow mode | [0.88, 0.975] | [0.88, 1] |
| Jackknife error / actual scatter | [0.88, 1.12] | [0.84, 1.12] |
| Derived flag, slow variance mode, error / scatter | [0.6, 1.15] | [0.53, 1.15] |
| Tools test: each error ratio, mean ratio | 0.4 to 1.7, 0.75 to 1.25 | 0.25 to 2.1, 0.58 to 1.37 |
| Tools test: values within n error bars | 4 | 7 |
| Marked reliable (tightened) | [0.88, 1] | [0.88, 0.985] |

Two labels in the tests are not exact: "expected 0.3-0.5" for the autocorrelation-window error
(measured 0.49 and 0.59) and "0.67 unbiased" in the equilibration check (0.70 for a
9-degree-of-freedom error bar). The docstring of `adept_stats.py` still says the autocorrelation
error is "about three times too small (see tests)"; the tests give 1.7 and 2.0 times.

### Real data (pilot runs with RESP charges, 7.2 ns of NPT after the 10% skip)

These rows come from the November code. The pilot records were not analyzed again on December 6,
so the flags and statuses below do not reflect the changes of this revision.

| Polymer | Density (g/cm3) | Single-run error | Autocorrelation error | Flag | Convergence |
|---|---|---|---|---|---|
| PS (P020001) | 1.00852 | 0.00023 | 0.00008 | reliable | converged, drift -0.10% |
| PMMA (P040048) | 1.03909 | 0.00027 | 0.00005 | unreliable (block correlation 0.35) | converged at 0.5%, drift +0.15% |

The PMMA density rises through the whole record (1.0373 after the first tenth, 1.0391 at the end),
which is what the flag reports. Fluctuation bulk modulus in the new format: PS 3.05 ± 0.05 GPa,
PMMA 3.91 ± 0.18 GPa, both "undetermined" at a 5% tolerance (the record cannot resolve a 5% drift in K).
With the November flag for derived quantities both error bars were marked reliable: PS block
correlation -0.11, trend p 0.49; PMMA block correlation 0.28, trend p 0.09. PMMA is just inside both
limits (0.3 and 0.05), so its flag is borderline, consistent with the slow decline of K seen in the
window test.

### Builder seed and force field used (added November 29, extended December 6)

- `1.AmorphousGeneration/apg_meta.py` seeds Python's `random` and `numpy.random` from `ADEPT_SEED`,
  which `Files/config.sh` takes from the replica map, and the RDKit embedding gets the same seed.
  Without `ADEPT_SEED` nothing is seeded, as before.
- The first version of this record said that pysimm draws the chain walk, the cell packing and its
  LAMMPS velocity seeds from Python's `random`. A later check of the pysimm source found that only
  the cell packing uses it. The seed makes replicas independent builds; it is not a promise of
  the same structure (see the container runs below). The pysimm version inside the container
  images is not pinned or recorded.
- Checked on the Mac: the same seed reproduces the `random` and `numpy.random` draws and the RDKit
  monomer conformer exactly; another replica's seed gives different ones; a missing or non-numeric
  seed leaves the builder unseeded. A seed that is not a positive integer now stops the run at the
  start instead.
- The builder writes `<PID>_builder_meta.json`: the force field applied at each stage, the charge
  scheme applied (`charge_method_applied`, the scheme of the last charge stage, for example `zero`
  after a fallback; per stage in `charge_by_stage`), the seed applied and `charge_source`.
  `APG_resp.py` was not seeded and wrote no builder record before December 6.
- Every result file carries `force_field_used`, `seed_applied` and `charge_method_applied` next to
  the requested settings, and the collector groups ensembles by the force field used and the
  charge scheme applied. Checked: a run recorded as a Dreiding fallback is kept out of the GAFF2
  ensemble; a zero-charge build is kept out of the Gasteiger ensemble; a structure with no builder
  record gives empty fields and no error.

## Not done

- **The real builders, in part.** `APG_qm.py` with RESP ran in the container on December 6 (fit and
  shared charges, 8 builds; see "OSPool container runs"). `APG_gas.py` and `APG_resp.py` with the
  December 6 changes, a fallback to zero charges, and ESP ran only with the stand-ins for pysimm,
  RDKit and Psi4.
- **A full HTCondor run with the December 6 code.** The 8 builds of December 6 were submitted with
  `Files/prepare_submit.sh` and the new input list, but ran the build stage only: no optimization,
  no MD, no structure step, no result file, no eviction and restart (so the frozen run identity
  and exit status 3 were not exercised on OSPool).
- The integration part of `tests/test_tc_resume.sh` (it needs an `eq2.data` file and LAMMPS) and
  the tools test on a machine without RDKit.
- The pilot records of the "Real data" table were not analyzed again.
- Partly fixed or not fixed, as described above: the trend test with modes slower than the record
  and with weak slow modes; the blocking error for long correlation times; small transients under
  `--auto-equil`; the single-run error with a slow mode the record does not resolve; the KFLUCT
  error bar with a slow volume mode.
- Open decisions: the loosened test bands; the autocorrelation FFT change that no check detects;
  blank `charge_method_applied` in older result files; exit status 3 leaving the HTCondor queue as
  a finished job; the collector's exit status 0 with warnings.
- The LAMMPS thermostat and velocity seeds in `2.Simulations` are the same for every replica.
  Replicas differ through their built structures.
- Two builds with the same seed on the same machine have not been compared.
- `container/adept.def` still clones pysimm without a pinned commit.
- Only density and the fluctuation bulk modulus write result files. The other properties are Phase 2.
- OpenMM and other force fields are named in the configuration but refused.

## OSPool container runs (November 29 to December 6, 2026)

Image `adept-v4.sqsh`. Commit b94e99c for the runs of November 29 to December 1, commit 9aacc77 for
the runs of December 6 (named as such below).

- **Tests in the container:** all 138 checks of that commit passed (Python 3.10.20, numpy 2.2.6,
  scipy 1.15.2, RDKit 2026.03.5), the same as on the Mac. No output of that run was saved in this
  folder.
- **Tests in the container, December 6 (commit 9aacc77):** all seven test commands pass, 866 PASS
  lines, 0 FAIL ([test_output_container_2026-12-06.txt](test_output_container_2026-12-06.txt)). A
  first run on commit 396e27a passed the statistics, tools, shared-charges and configuration tests
  and then failed "the structure was packed with Python's random seeded with 111" in
  `tests/test_pipeline_glue.sh`: `setup_env.sh` prefers the container runtime
  (`/opt/conda/envs/polymer-workflow`) over the runtime in the test sandbox, so the test ran the real
  builders instead of the stand-ins in `tests/builder_fakes` and took more than 20 minutes. This was
  a fault of the test, not of the pipeline. The sandbox copy of `setup_env.sh` now looks for the
  container runtime at a path that does not exist (commit 9aacc77), and the test passes in the
  container in about one minute.
- **Shared RESP charges with the real builder, December 6 (commit 9aacc77, build stage only):**
  two fit builds under the base PIDs (polyethylene `*CC*`, 477 s; poly(vinyl chloride) `*CC(*)Cl`,
  1321 s; 16 cores, first start each) each wrote `<PID>_monomer_charges.json` (8 atoms of the
  H-capped repeat unit, sum of charges zero) and a builder record with `charge_method_applied`
  "resp" and `charge_source` "fit". After `apg_charges.py collect`, three replicas per polymer were
  built with `ADEPT_CHARGES_FROM=charges` (the folder added to `transfer_input_files`). All six
  finished at the first start in 295 to 582 s. Each log says "charges read from ... (fitted by
  build ...); no QM fit in this build" and holds no Psi4 output; the builder records give
  `charge_source` "file", the SHA-256 of the collected file, the PID of the fit build, and the seed
  of the replica map as `seed_applied`. The charges in each replica's own charge file equal the
  fit to every digit, and the atom charges in the six built cells (3,648 atoms each) are the same
  set as in the cell of the fit build of that polymer; the net charge of a cell is below 1e-5 e.
  The jobs were prepared with `Files/prepare_submit.sh`, which wrote VERSION; run records and
  charge files carry commit 9aacc77. Two limits of `Files/prepare_submit.sh` seen here: it accepts
  only `queue ... from <file>` (not a generated list such as `from seq 1 2 |`), and its "ADEPT2
  config" line shows the charge scheme of `adept2.conf`, not the one the submit file's environment
  line sets.
- **Builder record:** every build wrote `<PID>_builder_meta.json` with `force_field_used` gaff2 and the
  seed from `replicas.csv`; the log prints `builder seeded with ADEPT_SEED=...`.
- **Same seed, two builds (PMMA, P040048R1, seed 1189086079), on two different machines:** the cells
  are NOT identical. The monomer conformer and the first four chain-growth steps agree to every printed
  digit, and the LAMMPS input is the same. The builds part at the fourth relaxation: the two runs start
  it from the same temperature and volume but report starting energies of 2.9e26 and 2.9e27 kcal/mol
  (two atoms nearly on top of each other), so a last-digit difference between the two processors is
  amplified and the chains differ from there on.
- **What this means:** `ADEPT_SEED` fixes the draws it reaches (Python's `random`, `numpy.random`
  and the RDKit embedding) but does not make a build repeat exactly on another machine. Replicas are
  still independent builds, which is what the ensemble error needs. Exact repetition on the same
  machine has not been tested.
- **First real replica (PMMA R1, Gasteiger charges):** density 1.0118 ± 0.0012 g/cm3, error bar
  unreliable (block correlation 0.90); fluctuation K 2.94 ± 0.04 GPa, undetermined at 5%. With the
  November code the density was labeled drifting and the K error bar reliable. With the December 6
  code the density is undetermined (fitted drift +0.86%, slow mode) and the K error bar is not
  marked reliable (15 independent samples in the volume record). Result files carry the force
  field and seed.

## Real ensemble (December 2, 2026; analyzed again December 6, 2026)

PS (P020001) and PMMA (P040048), five independently built replicas each, GAFF2 with Gasteiger charges,
commit b94e99c. All 10 jobs finished (60 evictions in total, 2 to 16 starts per job; the stage
checkpoints carried them through). `collect_results.py` was run on the returned result files on the Mac
(ap40 has no numpy outside the container).

- **PS same-seed pair, two machines:** not identical, as for PMMA. The monomer conformer matches; the
  chains differ from the first growth step. Two different seeds differ already in the conformer.
  No cause was identified for PS, so a source of randomness that the seed does not reach is not
  ruled out.
- **Builder record:** all 12 builds recorded gaff2 and the seed from `replicas.csv`; the collector
  grouped the runs into four ensembles of five. These builds predate `charge_method_applied`, so
  that column is blank for all 20 rows.

Tables in `ensemble_PS_PMMA_2026-12-02/`:

- `ADEPT2_results.csv`, `ADEPT2_ensemble.csv`: the tables of December 2, kept as they were.
- `ADEPT2_results_reanalyzed_2026-12-06.csv`, `ADEPT2_ensemble_reanalyzed_2026-12-06.csv`: the same
  10 saved NPT records analyzed with the December 6 code
  (`bash Files/backfill_results.sh --force` and `collect_results.py`). Rerun for this record:
  `calc_series.py` and `calc_Kfluct.py` of this branch on the 10 records give the values, errors,
  flags and statuses of the run table.

What changed between the two sets: nothing in the values, the single-run errors, or the ensemble
mean, scatter, standard error and 95% half-width. Seven labels of the run table, and `chi2_red`,
`chi2_p`, `n_converged` and `n_err_reliable` of the ensemble table, changed as listed below.

| Polymer | Property | Mean | Scatter (std) | 95% half-width | rms single-run error | Scatter / single-run | Error bars counted reliable |
|---|---|---|---|---|---|---|---|
| PS | density, g/cm3 | 1.0088 | 0.0045 | 0.0056 | 0.00065 | 6.9 | 0 of 5 |
| PS | fluctuation K, GPa | 3.15 | 0.10 | 0.12 | 0.074 | 1.3 | 3 of 5 (4 of 5 on December 2) |
| PMMA | density, g/cm3 | 1.0351 | 0.0154 | 0.0191 | 0.00081 | 19 | 0 of 5 |
| PMMA | fluctuation K, GPa | 3.58 | 0.40 | 0.49 | 0.097 | 4.1 | 0 of 5 (2 of 5 on December 2) |

Chi-square of the scatter against the single-run errors:

| Polymer | Property | `chi2_red`, December 2 | `chi2_red`, December 6 | Expected (`chi2_red_expected`) | `chi2_p`, December 2 | `chi2_p`, December 6 |
|---|---|---|---|---|---|---|
| PS | density | 103.7 | 79.6 | 1.22 | 1.7e-88 | below 5e-05 |
| PS | fluctuation K | 1.842 | 1.401 | 1.59 | 0.118 | 0.392 |
| PMMA | density | 893.9 | 892.5 | 1.23 | 0 | below 5e-05 |
| PMMA | fluctuation K | 64.97 | 58.07 | 1.61 | 4.8e-55 | 1.0e-4 |

The two density p values are at the floor of the 20,000 draws (4.99975e-05 in the table) and are
upper bounds; `chi2_p_method` of these two rows in the saved ensemble table ends with "no draw
reached the observed chi-square, so chi2_p is an upper bound (p < 5e-05)".

Labels of the single runs (December 2, then December 6 where it changed):

| Run | Density status (tolerance 0.5%) | K status (tolerance 5%) | K error bar marked reliable |
|---|---|---|---|
| PS R1 | drifting | undetermined | yes, now no (11 independent samples in the volume record) |
| PS R2 | converged, now undetermined | undetermined | yes |
| PS R3 | converged, now undetermined | undetermined | yes |
| PS R4 | undetermined | drifting | no |
| PS R5 | converged | undetermined | yes |
| PMMA R1 | drifting, now undetermined | undetermined | yes, now no (15 independent samples) |
| PMMA R2 | converged, now undetermined | undetermined | no |
| PMMA R3 | drifting | undetermined | no |
| PMMA R4 | converged | drifting | no |
| PMMA R5 | converged | drifting | yes, now no (status drifting) |

No density error bar is marked reliable in either set. The block correlations of the 10 density
records are 0.30 to 0.91.

What the real ensemble shows:

- **Density:** replicas differ by 7 times (PS) and 19 times (PMMA) more than the single-run error bars
  allow. The reliability flag marked all 10 density error bars unreliable, which is the correct call.
- **Convergence status does not catch this.** With the December 6 code 3 of the 10 density runs are
  labeled converged at the 0.5% tolerance, 5 undetermined and 2 drifting (6, 1 and 3 on December 2).
  The PMMA replicas span 1.012 to 1.053 g/cm3 (4%). The two PMMA runs that are still "converged"
  (R4 and R5) differ by 0.0010 g/cm3, with single-run errors of 0.00014 and 0.00019. Each run is
  steady within itself around a different density. "Converged" means no drift inside one run, not
  agreement between builds.
- **A drift above the tolerance can read "undetermined".** PMMA R1 has a fitted density drift of
  +0.86% over the record, above the 0.5% tolerance; the finer block values around the fitted line
  are correlated by 0.81. It was "drifting" on December 2 and is "undetermined" now, because with
  a slow mode the rule asks that the whole plain 95% interval of the drift lie outside the tolerance.
- **PS fluctuation K:** scatter matches the single-run errors (ratio 1.3; `chi2_red` 1.40 about the
  weighted mean against 1.59 expected; p = 0.39 allowing for the 4 degrees of freedom of each
  error, 0.23 with the errors taken as exact).
- **PMMA fluctuation K:** scatter is 4 times the single-run errors, and no error bar is counted
  reliable. On December 2 the flag passed two runs (2.94 ± 0.04 and 3.66 ± 0.06 GPa) that disagree
  by far more than their error bars; both are now marked not reliable.
- **K and density.** The PMMA replica with the lowest density has the lowest K, but over the five
  replicas the relation is not established (Pearson correlation 0.69, p = 0.19; the highest K, 4.00
  GPa, is at the middle density 1.0337). The first version of this record said "K follows the
  density of the replica", which five replicas do not support.
- **Window value and whole-record value of K** (rerun for this record; not in the saved tables).
  In three runs the K of the whole record lies far below the 5-window value: PS R1 2.32 ± 0.21
  against 3.19, PMMA R1 2.22 ± 0.22 against 2.94, PMMA R3 2.41 ± 0.11 against 3.53 GPa. These are
  the three runs whose density drifts by about 1% over the record (10 to 15 independent samples in
  the volume record); a volume drift lowers the whole-record value (see the coverage table of the
  KFLUCT section). In the other seven runs the two values differ by 0.02 to 0.16 GPa.
- **Conclusion:** for these glasses the single-run error bar measures noise within one trapped
  structure. The ensemble error bar is the only one that reflects structure-to-structure differences,
  and it should be the reported uncertainty. The December 6 changes do not alter this.

Not judged here: agreement with experiment (Gasteiger charges give low densities; that belongs to the
density record).

## Charge-fit checkpoint and restart: real runs (December 23 to 24, 2026)

Code at commit 7ec381a (the rule "three steps that leave the geometry unchanged" of c032554 came
later and has not run in a real fit). ωB97M-D3BJ/6-31G(d,p), RESP, build stage only.

- **Tests in the container.** OSPool (cluster 16279161): every suite exits 0 except one tolerance
  in `tests/test_fit_psi4.py` that was too tight for a restart in other coordinates (loosened in
  d494d6e). Anvil (job 22917478, same container image): `tests/test_fit_checkpoint.py` and
  `tests/test_fit_psi4.py` pass.
- **Fits that never got stuck are unchanged.** Polyethylene and poly(vinyl chloride) converge in
  8 and 9 steps on OSPool and give the charges of December 6 (largest difference 5.6e-8 e and
  4.4e-7 e).
- **The two fits that failed on December 6 now converge** (Anvil, 16 cores, one job each, no
  restart of the job):

  | Polymer | Stuck in internals | Converged | Wall time | Build |
  |---|---|---|---|---|
  | Polysulfone (56 atoms) | steps 6 to 13, then `both` | step 174 | 19.4 h | finished |
  | Polyetherimide (71 atoms) | up to step 17, then `both` | step 79 | 16.8 h | finished |

  The stall rule fired in both, and the geometry moved again at once. Most of the steps after
  that are slow settling on a flat torsional surface: the forces are near the limit while the
  energy still falls by 1e-5 to 4e-5 hartree per step.
- **How much the charges depend on where the optimization stops.** RESP charges were fitted at
  geometries taken along the two Anvil runs (checkpoint marked `optimized`, so the build goes
  straight to the charge fit) and compared atom by atom with the charges at the converged
  geometry:

  | Polymer | Step | Energy above the final (kcal/mol) | Largest force (limit 3e-4) | Largest charge difference (e) | RMS (e) | Atoms above 0.05 e |
  |---|---|---|---|---|---|---|
  | Polysulfone | 20 | 3.79 | 4.7e-4 | 0.141 | 0.032 | 6 of 56 |
  | Polysulfone | 41 | 2.78 | 4.9e-4 | 0.162 | 0.040 | 8 |
  | Polysulfone | 78 | 1.34 | 6.3e-4 | 0.080 | 0.024 | 5 |
  | Polysulfone | 128 | 0.40 | 9.8e-4 | 0.048 | 0.019 | 0 |
  | Polyetherimide | 22 | 0.49 | 4.2e-4 | 0.043 | 0.015 | 0 of 71 |
  | Polyetherimide | 40 | 0.24 | 1.8e-4 | 0.042 | 0.011 | 0 |
  | Polyetherimide | 67 | 0.09 | 1.9e-4 | 0.017 | 0.006 | 0 |

  For polysulfone the largest difference is on one carbon (0.15 e at step 20 against 0.29 e at
  the end). A geometry with forces near the limit can therefore still carry charges 0.1 e away
  from the converged ones, so the convergence criteria were left as they are.
- **The converged geometry is a local minimum, not the lowest conformer.** A copy of the
  polyetherimide fit on OSPool that never left internal coordinates is 1.1 kcal/mol below the
  Anvil minimum at step 68 and still moving. The fitted charges are those of one conformer of the
  capped repeat unit. This was so before the change as well. Within a campaign all replicas of a
  polymer use the same fitted charges (shared charges, above).
- **Frequent restarts are costly.** Four copies on OSPool ran with a checkpoint exit every hour
  (a test setting; the default is 4 hours). Each restart rebuilds the model Hessian. After about
  26 hours none had converged: polysulfone at steps 155 and 123 (1.8 and 2.8 kcal/mol above the
  Anvil minimum), polyetherimide at step 109 (0.04 kcal/mol above it) and at step 68 (still in
  internals). The exit and the resume themselves work on every machine the jobs landed on.

Not done: saving the optimizer's Hessian in the checkpoint; a fit of this size through the whole
chain with evictions at the default checkpoint interval.
