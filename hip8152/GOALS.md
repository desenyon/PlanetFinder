# HIP 8152 follow-up log

## Objective

Determine whether a planet orbiting HIP 8152 causes the 5.839-day signal. Require independent evidence for a defensible confirmation or a decisive alternative explanation. The [conditional statistical validation](README.md) and [earlier archive tests](ARCHIVES.md) are the starting point. A reanalysis of the same light or spectra is a robustness check.

## How each cycle works

1. Review the last result and identify a specific measurement that could change the conclusion. Record the question, test and decision rule before examining its result.
2. Search public archives and publications using the sky position, Hipparcos, TIC and TOI identifiers. Match observation times, instruments and exposure IDs against the existing inventory. Record failed queries separately from empty results.
3. Analyze new measurements against the fixed [transit prediction](CONFIRMATION.md). Include sensitivity checks, positive controls and plausible alternative explanations. Keep negative and contradictory results.
4. Reproduce the results, publish only small summaries, code and source references, and verify the remote commit. Keep raw observations local. Record what changed and the next useful test.

## Cycle 1 · 14 December 2026 · Full ESPRESSO spectra

**Question.** Does a measurement from the stellar absorption lines themselves reproduce the motion inferred from the pipeline velocity tables? The 26 spectra are independent of TESS but are the same observations as the earlier ESO and DACE velocity reductions.

**Test before fitting.** Retrieve the full public ESO S1D spectra, verify their identity against the original header hashes, and estimate relative velocities from the common barycentric wavelength grid without using the published velocity values or the transit phase in the extraction. Use 4,200–5,700 Å for the primary fit. Test 4,200–5,000 Å and 5,000–5,700 Å separately. Compare a redder 5,700–6,250 Å region as a diagnostic sensitive to atmospheric contamination. Compare recovered velocities with published values only after extraction.

Use a small injected shift to check the sign and scale. Fit the known b and c clocks and the candidate clock together, with instrument-specific offsets and jitter. Evaluate ESPRESSO alone and in combination with Keck. Test a drift and a free candidate phase. Treat an unstable, low-significance or wavelength-dependent amplitude as inconclusive. A strong detection would require further checks of the host, activity, aliases and reduction choices before a confirmation claim. Do not select a wavelength interval by the significance it produces.
