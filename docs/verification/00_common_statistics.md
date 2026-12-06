# Verification record 00: common statistics, result files and run configuration

Date: November 28, 2026; updated November 29, 2026 (builder seed, force field used, reliability flag
for derived quantities). Branch `adept2-framework`. Machine: Mac (Python 3, numpy 2.4.4, scipy 1.17.1).
Not yet run inside the OSPool container. Raw output of every check:
[test_output_2026-11-29.txt](test_output_2026-11-29.txt) (138 checks, all pass); the November 28
output (121 checks) is kept as [test_output_2026-11-28.txt](test_output_2026-11-28.txt).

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
| Short record, 10 independent samples | 0.73 | 100% |
| Strong slow mode, record = 7 slow times | 0.67 | 98% |
| Strong slow mode, record = 2 slow times | 0.36 | 99% |
| Weak slow mode, record = 7 slow times | 0.72 | 21% |
| Weak slow mode, record = 2 slow times | 0.48 | 28% |

**Limitation.** A weak relaxation slower than the blocks is missed three times out of four, and
the error bar is then too small by up to a factor of two. No single-run estimate can see a mode it
has not sampled. The ensemble error bar is the check on this.

### Error of a derived quantity (block jackknife)

Variance of an AR(1) series (the same kind of quantity as a fluctuation formula), 500 series:
mean / exact 0.999; error bar / actual scatter 0.99; fraction within 1 error bar 0.68
(expected 0.66). For a plain mean the jackknife equals the block standard error to 1e-4.

**Reliability flag for a derived quantity** (`function_reliability`, added November 29). The
quantity is evaluated on 40 consecutive blocks; the flag is raised when neighboring block values
are correlated (lag-1 correlation above 0.3) or the 10 block values show a significant trend.
There is no autocorrelation-time test, because a derived quantity has no single series to take it
from. Test quantity: the variance of noise whose amplitude carries a slow mode, 300 to 500 series.

| Case | Error bar / actual scatter | Marked unreliable |
|---|---|---|
| Stationary (AR(1) variance) | 0.99 | 6% (false alarms) |
| Slow mode in the variance, 2 flag blocks long | 0.71 | 99% |
| Slow mode longer than the record | 0.11 | 100% |
| Weak slow mode longer than the record | 0.18 | 37% |

**Limitation.** As for a plain mean, a weak mode slower than the record is mostly missed (63% of
the time here) and the error bar is then far too small. Only the ensemble error bar catches it.

### Convergence check

| Case (200 to 500 series) | Result | Expected |
|---|---|---|
| Stationary data called "drifting" (tolerance 0) | 5.0% | 5% |
| Stationary, precise data, tolerance 1%: "converged" | 100% | 100% |
| Mean relaxing by 5% over the record, tolerance 1%: "drifting" | 100% | 100% |
| Fitted drift / exact drift of that relaxation | 1.002 | 1 |
| Noisy record, tolerance 0.1%: "undetermined" | 95.5% | about 95% |

### Equilibration detection

A transient 11 standard deviations high with time constant 2,000 samples: the detected start was
3.1 time constants in (median). The mean after the cut was off by 0.86 error bars (median),
against 0.67 for an unbiased estimate, so a small residual bias remains. Without the cut the bias
was 1.25 (exact 1.25). On stationary data the detected start was 0. `calc_series.py` uses a
fixed 10% skip by default; `--auto-equil` turns the detection on.

### Ensemble statistics

| Check | Result | Exact |
|---|---|---|
| Mean, standard deviation, standard error, 95% half-width of {1, 2, 3, 4, 6} | 3.2, 1.9235, 0.8602, 2.3884 | same |
| Coverage of the 95% interval, 5 runs, 4,000 trials | 0.952 | 0.95 |
| Scatter called "explained" when the single-run errors are right | 0.953 | 0.95 |
| Called "explained" when the single-run errors are 3 times too small | 0.0965 | 0.0986 |
| Called "explained" when they are 10 times too small | 0.00075 | 0.0001 |

**Limitation.** With 5 runs the chi-square test misses a threefold underestimate of the
single-run error one time in ten.

### Result files, replica list, collector, configuration

- Result file: value and error survive a write and read unchanged; NaN is stored as null; a file
  with another schema is rejected.
- `make_replicas.py`: names, map and seeds as specified; seeds are reproducible; duplicate PIDs are refused.
- `calc_series.py` on six synthetic runs with known means: each value equals the direct mean;
  all six are within 1.6 error bars of the truth; error bars are 0.77 to 1.36 times the exact standard error.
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
With the flag for derived quantities both error bars are marked reliable: PS block correlation
-0.11, trend p 0.49; PMMA block correlation 0.28, trend p 0.09. PMMA is just inside both limits
(0.3 and 0.05), so its flag is borderline, consistent with the slow decline of K seen in the window test.

### Builder seed and force field used (added November 29)

- `1.AmorphousGeneration/apg_meta.py` seeds Python's `random` and `numpy.random` from `ADEPT_SEED`,
  which `Files/config.sh` takes from the replica map. pysimm draws the chain walk, the cell packing
  and its LAMMPS velocity seeds from Python's `random` (checked in the pysimm source), and the RDKit
  embedding gets the same seed. Without `ADEPT_SEED` nothing is seeded, as before.
- Checked on the Mac: the same seed reproduces the `random` and `numpy.random` draws and the RDKit
  monomer conformer exactly; another replica's seed gives different ones; a missing or non-numeric
  seed leaves the builder unseeded.
- The builder writes `<PID>_builder_meta.json` (force field applied at each stage, seed applied).
  Every result file now carries `force_field_used` and `seed_applied` next to the requested force
  field, and the collector groups ensembles by the force field used. Checked: a run recorded as a
  Dreiding fallback is kept out of the GAFF2 ensemble; a structure with no builder record gives
  empty fields and no error.

## Not done

- The LAMMPS thermostat and velocity seeds in `2.Simulations` are the same for every replica.
  Replicas differ through their built structures.
- Two builds with the same seed on the same machine have not been compared.
- Only density and the fluctuation bulk modulus write result files. The other properties are Phase 2.
- OpenMM and other force fields are named in the configuration but refused.

## OSPool container runs (November 29 to December 1, 2026)

Commit b94e99c, image `adept-v4.sqsh`.

- **Tests in the container:** all 138 checks pass (Python 3.10.20, numpy 2.2.6, scipy 1.15.2,
  RDKit 2026.03.5), the same as on the Mac.
- **Builder record:** every build wrote `<PID>_builder_meta.json` with `force_field_used` gaff2 and the
  seed from `replicas.csv`; the log prints `builder seeded with ADEPT_SEED=...`.
- **Same seed, two builds (PMMA, P040048R1, seed 1189086079), on two different machines:** the cells
  are NOT identical. The monomer conformer and the first four chain-growth steps agree to every printed
  digit, and the LAMMPS input is the same. The builds part at the fourth relaxation: the two runs start
  it from the same temperature and volume but report starting energies of 2.9e26 and 2.9e27 kcal/mol
  (two atoms nearly on top of each other), so a last-digit difference between the two processors is
  amplified and the chains differ from there on.
- **What this means:** `ADEPT_SEED` fixes the random draws but does not make a build repeat exactly on
  another machine. Replicas are still independent builds, which is what the ensemble error needs. Exact
  repetition on the same machine has not been tested.
- **First real replica (PMMA R1, Gasteiger charges):** density 1.0118 ± 0.0012 g/cm3, flagged
  drifting and error bar unreliable (block correlation 0.90); fluctuation K 2.94 ± 0.04 GPa,
  reliable, undetermined at 5%. Result files carry the force field and seed.

## Real ensemble (December 2, 2026)

PS (P020001) and PMMA (P040048), five independently built replicas each, GAFF2 with Gasteiger charges,
commit b94e99c. All 10 jobs finished (60 evictions in total, 2 to 16 starts per job; the stage
checkpoints carried them through). `collect_results.py` was run on the returned result files on the Mac
(ap40 has no numpy outside the container). Tables: `ensemble_PS_PMMA_2026-12-02/`.

- **PS same-seed pair, two machines:** not identical, as for PMMA. The monomer conformer matches; the
  chains differ from the first growth step. Two different seeds differ already in the conformer.
- **Builder record:** all 12 builds recorded gaff2 and the seed from `replicas.csv`; the collector
  grouped the runs into four ensembles of five.

| Polymer | Property | Mean | Scatter (std) | 95% half-width | rms single-run error | Scatter / single-run | Error bars flagged reliable |
|---|---|---|---|---|---|---|---|
| PS | density, g/cm3 | 1.0088 | 0.0045 | 0.0056 | 0.00065 | 6.9 | 0 of 5 |
| PS | fluctuation K, GPa | 3.15 | 0.10 | 0.12 | 0.074 | 1.3 | 4 of 5 |
| PMMA | density, g/cm3 | 1.0351 | 0.0154 | 0.0191 | 0.00081 | 19 | 0 of 5 |
| PMMA | fluctuation K, GPa | 3.58 | 0.40 | 0.49 | 0.097 | 4.1 | 2 of 5 |

What the real ensemble shows:

- **Density:** replicas differ by 7 times (PS) and 19 times (PMMA) more than the single-run error bars
  allow. The reliability flag marked all 10 density error bars unreliable, which is the correct call.
- **Convergence status does not catch this.** Six of the 10 density runs are labeled converged at the
  0.5% tolerance, yet the PMMA replicas span 1.012 to 1.053 g/cm3 (4%). Each run is steady within itself
  around a different density. "Converged" means no drift inside one run, not agreement between builds.
- **PS fluctuation K:** scatter matches the single-run errors (ratio 1.3, chi-square p = 0.12).
- **PMMA fluctuation K:** scatter is 4 times the single-run errors. The flag caught 3 of 5; the two runs
  it passed (2.94 ± 0.04 and 3.66 ± 0.06 GPa) disagree by far more than their error bars. K follows the
  density of the replica (lowest density, lowest K).
- **Conclusion:** for these glasses the single-run error bar measures noise within one trapped
  structure. The ensemble error bar is the only one that reflects structure-to-structure differences,
  and it should be the reported uncertainty.

Not judged here: agreement with experiment (Gasteiger charges give low densities; that belongs to the
density record).
