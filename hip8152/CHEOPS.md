# Do the TESS predictions recur in CHEOPS?

## First inventory

**No convincing repeat detection.** We matched all 2,938 observations in the [ESASky](https://sky.esa.int/esasky-tap/tap/sync) CHEOPS table through 30 December 2023. The [fixed test](GOALS.md#fixed-test-before-fitting-the-new-cheops-fluxes) covered the 66 velocity predictions first, then the same TESS quality cuts on additional stars. We retained distinct observation IDs within six arcseconds of exactly one ExoFOP target. The five visits to HIP 8152 coincide with the [earlier sample](measurements/cheops_epochs.csv). None covers the 5.839-day transit. This index has no TOI-669 visit.

| Set | Predictions checked | Potential coverage | Measurable | Multiple visits |
|---|---:|---:|---:|---:|
| Velocity survey | 66 | 11 | 4 new + 1 previous | 3 new + 1 previous |
| Other predictions at matched targets | 74 | 51 | 32 | 21 |

[HD 189733](LEGACY.md) is the previous result. For the other 61 predictions we downloaded all 294 default light curves on 50 stars. Of 238 potential visit and prediction pairs, 234 contain a recorded exposure in the transit window. **89** pass the measurement cuts. The tables count each visit once per prediction. Different predictions tested on a single star can share frames.

### The strongest results

| Star | Period (days) | TESS (ppm) | Independent CHEOPS (ppm) | Interpretation |
|---|---:|---:|---:|---|
| WASP-3 | 0.721672 | 75 | 195 ± 88 | Largest positive result, four visits |
| HD 97658 | 0.858506 | 33 | 119 ± 66 | Largest in the velocity survey, one visit |
| KELT-9 | 0.592448 | 92 | −32 ± 29 | Most sensitive test, four visits covering eleven bracketed epochs |

WASP-3 gives 2.22 standard errors before accounting for the search across 62 predictions. A Gaussian one-sided tail multiplied by 62 is 0.82. This is a screening calculation. Correlated noise, small samples and the selection of transit times prevent interpreting it as a calibrated false-alarm probability. The quadratic fit gives 218 ± 111 ppm. All four predicted centers lie [within 2.35 hours](measurements/coverage35_centers.csv) of WASP-3 b's expected secondary eclipse. Extending the known-event masks by another 45 minutes per side leaves three measurements at 171 ± 115 ppm.

The 4.23-hour search template is also unusually long. At the [published stellar density](https://ui.adsabs.harvard.edu/abs/2017AJ....153..136S/abstract) of 0.77 g/cm³ an undiluted circular orbit allows 2.06 hours even across the center. An edge-on transit exactly at apoastron would require eccentricity 0.616 and closest approach only 1.06 stellar radii from the center. At the circular duration the depth is 77 ± 271 ppm. HD 97658 also favors a shorter duration geometrically, with a depth of 15 ± 70 ppm at 1.34 hours. These [physical checks](measurements/coverage35_physics.csv) use the nominal catalog densities and a radius ratio equal to the square root of depth. A search template can misestimate the actual duration.

Only KELT-9 reaches three nominal standard errors of sensitivity to the original depth. Its shorter period is within about two parts per million of **two fifths of KELT-9 b's period**. The search veto for factors of two and three misses this ratio. Both detrending models disfavor a stable 92 ppm dip at the fixed times. A different timing, depth or color would change the prediction. We cannot exclude all planets at these stars.

### Checks and reproduction

The [inventory](measurements/coverage35_inventory.csv) uses the [frozen TESS catalog](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59) and cycle 34 quality cuts. We allowed 0.008 days for light travel and timing in the initial metadata screen. We checked the FITS target, timestamp convention, monotonicity and duplicates before using barycentric exposure times. The [coverage counts](measurements/coverage35_visits.csv) retain discarded events. We removed nonzero EVENT or STATUS frames and masked predicted primary and secondary events with 24 extra minutes on each side, using both ExoFOP and [NASA Archive](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) ephemerides. Occultations use the edge-on eccentric solution where known, otherwise half a period. Timing errors and residual known-planet structure remain possible.

The [visit fits](measurements/coverage35_fits.csv) require two spacecraft orbits, ten in-transit samples and ten baseline points on each side of at least one event, plus thirty outside overall. We fitted all retained repetitions together within a visit. The model includes time, background and two roll harmonics. The larger of the scaled formal error and two 98.77-minute block estimates sets the minimum uncertainty. In 65 of 89 fits at least four displaced templates also supply a scatter estimate. The [combined error](measurements/coverage35_joint.csv) takes the larger of propagated error and visit scatter divided by the square root of the visit count. Multiplicative injections recovered 0.990–1.013 of the added depth. This checks the estimator's response at the specified time. It does not demonstrate detectability.

The [post-screen comparisons](measurements/coverage35_stress.csv) use formal and block errors throughout for like-for-like phase comparisons. Two of 123 other phase offsets with at least four visits score as high at WASP-3. Offsets overlap, so the rank is descriptive. Unmasking known transits gives [nine positive controls](measurements/coverage35_controls.csv) above five formal or block errors at HD 97658 and KELT-9. No WASP-3 b primary passed the same cuts. The simple trapezoid need not recover the precise depth of a limb-darkened planet.

Run `sh survey_replay.sh cheops` from [analysis](analysis/) with the [pinned packages](PLAN.md#reproduce-the-surveys). This checks the archive listing, [294 light curve hashes](analysis/coverage35.tsv), depth arithmetic, independent Kepler solutions and reference tables. Archive files stay local.

## Independent check with Geneva releases

The [Geneva CHEOPS archive](https://dace.unige.ch/cheops/) reaches 12 December 2026 in this snapshot. Its 9,062 entries represent 5,656 observation IDs. Of these, 5,633 have public light curves. We selected the latest available pipeline version per ID and removed **all 2,938** observations present in the ESA inventory. This leaves 2,695 distinct observation IDs, some from earlier years.

**HIP 8152** has no additional observation in this set. We found a January 2024 observation of **TOI-669** and downloaded [visit 2327780](measurements/geneva36_toi669.csv). Of 172 exposures, 168 pass quality cuts. Twenty-nine of those fall inside planet b's predicted transit. The last exposure precedes the predicted center for c by 31.36 hours. This observation cannot measure c's depth.

Of 1,818 visits within six arcseconds of a target, eleven had another match within the same radius. After excluding those, 333 targets remained. The [frozen search](measurements/geneva36_inventory.csv) found 204 predictions, of which 119 had potential coverage. TOI-2085 has a single listed event with no period for masking, so we excluded that prediction from depth fits. We acquired 579 FITS products including that visit and TOI-669. Observation IDs, target names, coordinates, time endpoints and hashes were checked.

### What repeated?

- **WASP-3** had the strongest positive result in the earlier sample. The three additional eligible visits at 0.721672 days all give negative fitted depths, together −110 ± 579 ppm. Their large scatter leaves the original 75 ppm prediction unresolved.
- **HD 209458** gives −18 ± 19 ppm in ten additional visits for a predicted 45 ppm. Across twelve visits the result is −9 ± 18 ppm. The quadratic baseline gives −1 ± 17 ppm.
- **MASCARA-1** gives −31 ± 31 ppm in six additional visits at 0.623595 days. Across nine visits the result is −37 ± 24 ppm for a predicted 62 ppm. A quadratic fit gives −33 ± 30 ppm. Both fits disfavor the exact equal-depth prediction. A measured depth difference alone cannot establish its cause.

In total, [423 visit and prediction pairs](measurements/geneva36_visits.csv) yielded [139 eligible fits](measurements/geneva36_fits.csv) under the same selection and noise model. Injections returned 0.989–1.014 of the nominal added signal. The [second sample](measurements/geneva36_joint.csv) measures 53 predictions, 29 on repeated visits. The largest positive result is 1.38 standard errors before accounting for the 119 opportunities. Even the best expected depth divided by measured error is only 2.73. This limits what can be ruled out.

Across both searches 159 distinct predictions had potential coverage and **76 received new depth measurements**, plus the previously tested HD 189733. We combined only the [13 predictions measurable in both](measurements/geneva36_pooled.csv), after testing the second sample separately. [Twelve of the 119](measurements/geneva36_ratios.csv) had periods within 0.5% of a known period multiplied by a fraction with numerator and denominator at most eight. These ratios flag possible aliases for investigation. Genuine resonances can also occur.

Run `sh survey_replay.sh geneva` from [analysis](analysis/) to reproduce the later search. The [acquisition code](analysis/geneva36.py) follows the public [DACE query interface](https://dace-query.readthedocs.io/) and uses [pinned file keys and checksums](analysis/geneva36.tsv). The archive search is limited to visit IDs through 50891 to distinguish this comparison from future releases. A replacement of a listed data product calls for a new comparison.
