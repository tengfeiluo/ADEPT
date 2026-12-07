# Verification records

ADEPT2 keeps one verification record per property and one for each shared component. A property
counts as verified when its record has every section below filled in.

| Record | Covers | Status |
|---|---|---|
| [00_common_statistics.md](00_common_statistics.md) | error bars, convergence checks, ensemble statistics, result files, replica list, configuration | checked on the Mac on December 6, 2026, after the audit fixes (865 checks). The same tests pass in the OSPool container (866 PASS lines, December 6, 2026); the first version (138 checks) passed there on November 29, 2026. Points that are partly fixed or open are listed in the record |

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
