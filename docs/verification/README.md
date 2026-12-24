# Verification records

ADEPT2 keeps one verification record per property and one for each shared component. A property
counts as verified when its record has every section below filled in.

| Record | Covers | Status |
|---|---|---|
| [00_common_statistics.md](00_common_statistics.md) | error bars, convergence checks, ensemble statistics, result files, replica list, configuration | verified November 28, 2026 (Mac only; not yet run in the OSPool container) |
| [structure_control.md](structure_control.md) | structure of built and equilibrated cells: growth control, restraints for the hot stages, standing check | verified December 24, 2026 (tests on the Mac and in the OSPool container; builds and equilibrations on OSPool; PDMS cannot be equilibrated; one RESP cis-PBD hold still running) |

## Template for a property record

1. **Definition.** The quantity, its units, the formula, and the simulation it comes from.
2. **Implementation.** Scripts, inputs, outputs, settings and their defaults.
3. **Code check.** An independent calculation of the same number from the same data (a second
   implementation, a brute-force version, or a case with a known answer), with the agreement found.
4. **Single-run error.** How the error bar is computed, and a test that it has the right size.
5. **Convergence.** The value against run length (or window, hold time, system size), the
   tolerance used, and the result on the test polymers.
6. **Ensemble.** Scatter between independently built samples, compared with the single-run error.
7. **Comparison.** Against experiment and published simulations, with sources.
8. **Limitations.** What the number does not mean, and when it should not be used.
9. **Test log.** Date, code commit, machine, and where the raw output is kept.
