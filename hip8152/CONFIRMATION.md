# How to test the 5.839-day signal at HIP 8152

The priority is to **identify the star that dims**. The [statistical analysis](README.md) disfavors modeled binaries and blends. It still depends on TESS systematics and the assumed stellar population. The inferred location shifts from 24.3 to 4.5 arcseconds from HIP 8152 when the pixel noise model changes. The [known planets](https://exoplanetarchive.ipac.caltech.edu/overview/HIP%208152) are b and c. The third signal has [already been reported](https://doi.org/10.5281/zenodo.24923376).

[Archive update](ARCHIVES.md) · The calibrated TESS response and source injections weaken the 24.3″ alternative. The 4.5″ alternative remains unresolved. Gaia, ASAS and WISE alone cannot distinguish the expected transit from zero. The best independent uncertainty in these tests is approximately 900 ppm in Gaia G. The alternate ESPRESSO fits give about 0.66 ± 0.33 m/s, close to the more demanding forecast below.

## 1. Test the prediction on a separate instrument

Use observations acquired independently of the TESS search. Freeze the following timing before looking at the brightness measurements.

- TIC 164767175, period 5.8392722606 days, reference transit center 2458387.25867834 BJD TDB, nominal duration 3.31 hours.
- [Predictions in geocentric UTC and BJD TDB](../results/round2/164767175_repeat_predictions.csv) include formal timing errors. Check spacecraft or observatory visibility separately. Allow at least one hour of baseline on each side and a margin for timing errors.
- Seek time series with enough spatial information to distinguish HIP 8152 from potential contaminants, plus simultaneous nearby-star controls. Compare out-of-transit and in-transit images. Check the localization using injected dips at both the target and displaced positions. Compare the recovery with b and c using the same procedures. Closely blended sources still need the existing contrast curves and stellar constraints.
- Fit each event and a common depth with transit timing held fixed first. Account for other transits, passband differences, stellar variability and correlated noise. Inspect out-of-transit control windows. A dip centered elsewhere would argue against HIP 8152 as the host. Multiple complete, precise non-detections should trigger a timing and artifact review.

A 187 ppm dip would give an expected signal-to-noise ratio of five if the independent **combined depth error** is at most 37.4 ppm. At 75 ppm uncertainty per complete event, five independent visits suffice in the white-noise approximation. Cadence-level scatter and fitted depth error are different quantities. Five archived CHEOPS visits missed the prediction and the overlapping Las Cumbres frames were calibrations.

## 2. Measure motion caused by the candidate

The present circular fit to 120 velocities gives a semi-amplitude of 0.803 ± 0.322 m/s. For a conservative planning target of five times the formal error, aim for a joint error near 0.16 m/s if that amplitude holds. The radial velocity should reverse direction half an orbit apart, with extrema near phases 0.25 and 0.75. Cover both extrema and intermediate phases over many cycles. Sample the known planets and stellar activity independently.

| Effective uncertainty per new velocity | Additional velocities at 0.803 m/s | Additional velocities at 0.630 m/s |
|---|---:|---:|
| 1.0 m/s | 59 | 107 |
| 1.5 m/s | 132 | 241 |
| 2.0 m/s | 234 | 427 |

Run `python analysis/forecast.py` from this directory. For independent measurements with uniform phase coverage and a known orbital clock, each new velocity adds mean information of 1/(2σ²) to the existing inverse variance. The 1.5 m/s example approximates the median fitted ESPRESSO uncertainty including jitter (1.43 m/s). The 0.630 m/s example reflects a quadratic drift fit. These forecasts describe expected precision. The counts can rise substantially with correlated stellar activity, uncertain amplitude, aliasing, seasonal gaps or extra fitted parameters. A 5σ target is a planning choice, with no guarantee of a detection.

Fit both known planets, instrument offsets, drift and stellar activity. Check the period and phase with the transit constraint relaxed, examine activity indicators at the same period, and repeat on withheld nights and separate spectrographs. A signal that depends on a few nights, activity or the chosen trend should remain tentative.

## 3. Evaluate the combined case

Re-run the blend analysis with the independent localization, measured passbands and updated uncertainties. Report competing explanations and null results alongside detections. A repeat on the correct star would address the biggest photometric concern. A robust, phase-consistent planetary mass would give dynamical confirmation. Either assessment must distinguish the evidence for a planet from discovery priority and catalog status.
