# HIP 8152 follow-up log

**Paused after cycle 50.** [Saved objective and restart prompt](../HANDOFF.md).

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

### Outcome · candidate remains unconfirmed

The [planned fit](https://github.com/desenyon/PlanetFinder/commit/b832fb6) yielded **1.130 ± 0.357 m/s** for the candidate in the joint sample. The number of distinct velocities remains 120. All uncertainties below are conditional on the indicated model. The repeated reductions, wavelength cuts and fits cannot be combined as separate detections.

| Wavelength (Å) | ESPRESSO, 26 visits (m/s) | With 94 HIRES visits (m/s) |
| --- | ---: | ---: |
| 4,200–5,700, primary | 1.266 ± 0.519 | 1.130 ± 0.357 |
| 4,200–5,000 | 1.453 ± 0.585 | 1.200 ± 0.378 |
| 5,000–5,700 | 0.881 ± 0.458 | 0.926 ± 0.335 |
| 5,700–6,250, diagnostic | −0.099 ± 0.786 | 0.656 ± 0.426 |

- **Calibration.** Each 512-pixel interval fits a scale, slope and Doppler shift relative to the shared mean spectrum. [Injected shifts](measurements/spectral_checks.csv) of ±3 m/s gave a gain of 0.9993 in the primary band. The 0.006 m/s recovery scatter tests the estimator on the same noisy pixels. It does not measure astronomical precision. The template and resampled pixels can introduce correlations.
- **Controls and phase.** [Joint fits](measurements/spectral_fits.csv) recover b and c at 2.590 ± 0.347 and 2.335 ± 0.348 m/s. Keck alone gives 0.992 ± 0.513 m/s for d. Allowing an arbitrary phase at the predicted period gives a negative-sine coefficient of 1.028 ± 0.376 and cosine coefficient of −0.321 ± 0.362 m/s. The data are consistent with the transit phase but constrain it weakly.
- **Stability.** Omitting one [night](measurements/spectral_nights.csv) at a time with fixed weights gives 0.910–1.216 m/s. A one-sided sign-flip test of null residuals clustered by integer BTJD gives 0.00186 at the fixed clock. This assumes independent clusters and does not account for multiple reductions. [Correlated noise](measurements/spectral_activity.csv) with exponential decay on 1–40 day scales gives 0.95–1.09 m/s without activity indicators. A quadratic drift reduces the fit to 0.834 ± 0.336 m/s (2.48σ). Omitting the two 2021 ESPRESSO visits gives 0.865 ± 0.331 m/s.
- **Possible bias.** The [paired primary minus red difference](measurements/spectral_colors.csv) has a 1.36 ± 1.10 m/s coefficient at the candidate phase. That is inconclusive. The primary minus ESO pipeline velocities have a 0.57 ± 0.28 m/s coefficient and correlate with the barycentric velocity correction (r = 0.44). These paired tests use equal weights and night-cluster errors. A shared stellar signal should cancel in a pair. The size of the difference warrants investigation.

### Independent photometry and archive refresh

The Geneva CHEOPS search timed out. ESA's [ESASky](https://sky.esa.int/) TAP service supplied all five public [light curves](analysis/cheops.tsv). Of 2,505 barycentric sample times including flagged points, **zero** fall in a predicted transit of d. The nearest falls 23.87 hours outside the window. The same timing check gives 148 samples in b windows and 113 in c windows. These [counts](measurements/cheops_epochs.csv) test coverage only.

The [inventory](measurements/inventory.csv) records searches by ID digest, with limits and filters in [inventory.py](analysis/inventory.py). Five TESS sectors, 94 selected Keck iodine visits and the same 26 ESPRESSO and two UVES products were recovered. No additional orbit-quality visits emerged from these searches. The two Zenodo reports were already known. DataCite includes related DOI versions. An empty arXiv metadata query cannot rule out mentions inside papers.

### Reproduction

With the [pinned environment](README.md), run `sh cycle1.sh` in `hip8152/analysis` for the spectra and CHEOPS measurements. Allow about 1 GB of downloads and several GB of working memory. The [full spectra](analysis/spectra.sha256) use the URLs of the corresponding .head entries in sources.tsv. Run `python inventory.py` separately for live coverage and literature updates. Compare changes with the checked-in inventory before replacing any summary. Requests can fail or return revised records.

## Cycle 2 · Atmospheric lines

**Test before fitting.** Use public HITRAN water and oxygen transitions in the 15,900–23,900 cm⁻¹ interval. Exclude the union over visits of ±8 km/s around their barycentric positions. Use line strengths ≥10⁻²⁵ for water and ≥10⁻²⁸ for oxygen in HITRAN units, then repeat at ≥10⁻²⁶ for water as a sensitivity check. Keep the earlier extraction, clocks and all four wavelength intervals. Report coverage losses, injection recovery, paired differences, correlations with barycentric velocity and the effect of adding a linear barycentric-velocity term for ESPRESSO. A material change in the primary fit or loss of precision weakens its interpretation. Stability alone cannot establish a planet.

### Outcome · 14 December 2026

The primary velocity amplitude survives both [predefined masks](https://github.com/desenyon/PlanetFinder/commit/daf973c). Allowing a linear trend with the ESPRESSO barycentric velocity correction (BERV) reduces the apparent significance to about 2.5σ. These are sensitivity tests of the same 120 visits.

| Primary band | Pixels excluded | Joint K (m/s) | Joint K with BERV term (m/s) |
| --- | ---: | ---: | ---: |
| Original | 0% | 1.130 ± 0.357 | 0.971 ± 0.375 |
| Standard | 4.65% | 1.146 ± 0.373 | 0.976 ± 0.390 |
| Stricter | 26.92% | 1.141 ± 0.365 | 0.984 ± 0.384 |

The public [HITRAN](https://hitran.org/) queries returned 70,507 water and 92 oxygen lines before selection. We used the main isotopologues, with line intensities at 296 K in cm⁻¹ per molecule cm⁻². The same pixels were excluded from every visit, with further losses from rejecting incomplete blocks. The strict mask raises the primary median formal velocity error from 0.47 to 0.60 m/s. Synthetic shift recovery gains remain between 0.997 and 1.001 across all bands. [Full fits](measurements/atmosphere_fits.csv)

The [paired differences](measurements/atmosphere_checks.csv) between the primary template and ESO velocities retain a correlation of 0.43–0.45 with BERV. The strict mask removes 60% of the red band and leaves the red ESPRESSO amplitude at 0.21 ± 1.03 m/s. These results disfavor the selected atmospheric lines as the sole cause of the primary signal. They cannot rule out weaker lines, stellar activity, seasonal sampling or other instrumental effects. A BERV term can also absorb real motion when phase coverage is sparse.

A wider position search found 96 HIRES frames, including exactly the 94 previously identified iodine visits and two without iodine. The ESO position search returned the same 30 science exposures. Keck KPF and NEID position queries returned no matches. These four queries are included in the [live inventory](analysis/inventory.py). Additional exploratory requests to CADC timed out, NOIRLab returned a database error and the OHP ELODIE and SOPHIE services returned HTTP 403. Their coverage remains undetermined.

After cycle 1, run `python atmosphere.py` and `python cycle_verify.py` from the analysis folder. The [manifest](analysis/hitran.tsv) identifies both source queries. The verification checks the mask direction, cross-cycle agreement and the eight measurement tables. The live inventory is intentionally excluded from numerical regression checks.

## Cycle 3 · Independent activity diagnostics and alias tests

**Question.** Does a stellar line-strength signal recur at 5.839 days, or can sampling of another periodicity account for the apparent velocities?

**Test before fitting.** Refresh the archive inventory and prioritize any genuinely new time series. Check the 94 Keck visits for available calcium indices and measure Hα and sodium line strengths directly in the ESPRESSO spectra. Compare the fixed candidate period with b, c and their first harmonics, include the effect of the observing window and BERV, and test the candidate coefficient with the indicators included. Use all valid visits and report sensitivity to missing data. Evaluate the published velocities and the primary template separately. A matching activity or alias signal warrants caution. Null activity tests alone cannot confirm a planet.

### Cycle 3 · Additional decisions before testing

The public [ASAS-SN Sky Patrol V3 catalog](https://asassn-v3.ifa.hawaii.edu/v3/stars/gaia/dr3/5140454049422547200) maps the Gaia ID uniquely to star 95588740. The 6,330 records in release 85548276addd484b include g and V photometry. Treat earlier ASAS-SN reductions as potentially overlapping. Use the V3 barycentric exposure midpoints, the website default quality exclusion (1559), positive finite detected flux with positive errors, and a separate strict cut (8063). Fit d, b and c separately at the existing ephemerides with the same trapezoid used for Gaia. Mask other transits with a 15-minute margin. Use camera and band baselines, inverse-variance weights and night-cluster errors. Compare g and V separately and check the recovery of a 187 ppm injection. A survey that cannot detect the expected dip cannot rule it out.

For ESPRESSO use fixed stellar rest wavelengths with a constant +41.45 km/s shift. Use 1.6 Å and 0.6 Å Hα cores and the two sodium D cores of width 0.5 Å, relative to nearby continuum bands. Use the wider Hα index and sodium together with Keck calcium as primary activity controls. Test fixed-period sine and cosine terms in each indicator with and without an ESPRESSO BERV term. Report the strongest correlations of the candidate waveform with sampled alternatives and repeat the joint velocity fits allowing for other harmonics.

### Outcome · 14 December 2026

The candidate survives the tests of a specific older false positive and of activity at the transit period. **There is still no independent transit detection.** The [test plan](https://github.com/desenyon/PlanetFinder/commit/b57c254) preceded the fits. All times and durations were held fixed.

#### Independent observations

[ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/v3/r/db0f41e10a70de2f/stars/95588740/lc?format=csv) provided 5,243 g and 1,087 V measurements. The default quality cut left 3,357 detections. Of 74 in the nominal d windows, 71 remained after masking the other transits. These sampled 29 different events. The average depth is consistent with both zero and 187 ppm.

| Test | Distinct events | Depth ± night-cluster error (ppm) |
| --- | ---: | ---: |
| d, both bands | 29 | −902 ± 3,563 |
| d, both bands, strict flags | 26 | −714 ± 3,919 |
| d, g only | 24 | −1,347 ± 2,099 |
| b, both bands | 20 | 897 ± 2,613 |
| c, both bands | 8 | −2,592 ± 6,703 |

A negative depth means a fitted brightening. Shifting the d prediction to 473 control phases gives 3,317 ppm scatter. Adding a synthetic 187 ppm dip changes the fitted depth by 187 ppm as expected for the linear estimator. Neither known planet is clearly detected. Multiple exposures from one night can share errors. The [full results](measurements/patrol_flux.csv) omit cluster errors for subsets sampling fewer than three events. Long-term systematics and timing uncertainty, especially before TESS, can further limit sensitivity.

The [archive refresh](measurements/inventory.csv) found no change in the successful prior queries. Geneva CHEOPS timed out again. ESA lists the same five visits. The ExoFOP inventory now tracks 59 files. The ASAS-SN monitor records source IDs, release and epoch counts. We did not add older ASAS-SN reductions to V3. The earlier ASAS-3 survey used a different instrument. MAST's broad footprint query and CADC timed out. OpenAlex rate limited the literature query. None of these failures establishes absence.

#### Stellar activity and velocities

We measured Hα and sodium D using the [common calibrated pixels](analysis/stellar.py) of all 26 ESPRESSO spectra. The activity comparison includes the 93 available Keck calcium indices, VLT line widths and bisectors and out-of-transit ASAS-SN brightness. The [clock tests](measurements/stellar_clocks.csv) fit sine and cosine terms at each of the three periods and their halves. They count how often 50,000 random sign flips of whole nights under the null produce at least the observed projected power. The tests assume independent nights and symmetric residuals.

No indicator has a strong response at 5.839 days. The smallest single-clock tail there is 0.31. **Sodium has a possible 2.920-day signal.** Its tail is 0.011 individually, 0.043 allowing for six clocks in that index and 0.081 for six clocks after including BERV. These values do not account for trying multiple indicators. Earth's atmosphere, sky emission and stellar activity could all affect this index.

| Keck plus VLT, 119 visits with complete indicators | ESO pipeline K (m/s) | Template K (m/s) |
| --- | ---: | ---: |
| No activity terms | 0.855 ± 0.322 | 1.193 ± 0.356 |
| Calcium, Hα and sodium | 0.914 ± 0.326 | 1.229 ± 0.361 |
| Also account for BERV | 0.874 ± 0.354 | 1.034 ± 0.378 |
| Also allow a free sinusoid at half the candidate period | 0.746 ± 0.374 | 0.854 ± 0.392 |

The [velocity fits](measurements/velocity_controls.csv) use separate offsets and jitter by instrument. Retaining the missing calcium visit with a mean index gives 0.805 ± 0.354 and 0.958 ± 0.379 m/s with activity and BERV. Indicator errors and model choice are outside these formal errors. Both velocity columns share exposures.

#### Could a different signal explain the dips?

The [Cacciapuoti et al. DAVE report](https://exofop.ipac.caltech.edu/tess/get_file.php?id=268620) labels a 6.191320-day signal in TESS sector 3 a false positive. At the reported 0.12-day duration, **no choice of epoch can overlap more than 3 of the 20 nominal windows** for d. The test lets even partial overlap count and holds both periods fixed. Excluding all of sector 3 leaves 17 windows at 186 ± 30 ppm. Excluding sectors 3 and 30 leaves 14 at 199 ± 32 ppm. The [sector tests](measurements/epoch_overlap.csv) use the original TESS data and retrospectively selected timing.

The [sampling analysis](measurements/velocity_aliases.csv) measures the maximum correlation with a sinusoid of any phase at each alternative frequency after subtracting instrument means. The 6.191320-day correlation falls from 0.75 for ESPRESSO alone to 0.10 for both instruments together. The two annual aliases still reach 0.52–0.53 jointly. Their equal-duration windows can overlap at most 8 or 9 of the 20 nominal transit windows. This geometry does not rule out a velocity artifact coinciding with an unrelated transit-like signal.

#### Reproduction and credits

Run `sh cycle1.sh` then `sh cycle3.sh` in the [analysis directory](analysis/) with the pinned environment. Cycle 3 downloads the five TESS light curves and the release-specific ASAS-SN CSV, checks hashes, and compares five compact tables. The DAVE period and duration are transcribed from pages 4 and 2 of ExoFOP file 268620. Run `python inventory.py` separately for live searches.

ASAS-SN Sky Patrol V3 release 85548276addd484b, serve ID db0f41e10a70de2f. Data credits include Shappee et al. (Sky Patrol V3, in preparation), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).

## Cycle 4 · Unresolved stellar companions

**Test before fitting.** Search ESO and Keck for public comparison spectra and any newly released observations. Test the 26 ESPRESSO spectra for a second stellar line system. Use wavelength intervals outside the sodium and Hα windows, stellar templates spanning different temperatures and injections over a grid of flux ratios and velocity separations. Evaluate a candidate secondary in separate wavelength ranges and compare its motion to the 5.839-day clock. Keep co-moving, very faint and out-of-fiber contaminants explicitly unconstrained where recovery fails. A null secondary search can narrow blend scenarios but cannot establish the planetary interpretation on its own.

### Cycle 4 · Search and recovery criteria before fitting

Use 4,500–5,100 and 5,100–5,700 Å separately. Align seven public ESPRESSO comparison spectra to the mean primary. Search with τ Ceti, HD 192310 and GJ 887. Inject different stars (HD 20794, HD 40307 and Barnard's star, respectively) to test sensitivity to a mismatched template. Use HD 69830 as a fixed primary comparison in the stationary search. Define ratios relative to the primary's local mean optical flux. Try 0.02%, 0.1%, 0.3%, 1%, 3% and 10%. These are illustrative tests of spectra entering the fiber.

- **Moving lines.** Remove the mean of the 26 spectra and combine correlations along circular orbits with the candidate's period and epoch. Test both velocity signs, semi-amplitudes of 10–120 km/s in steps of 2 and offsets of ±80 km/s in steps of 1. Score by the weaker of the two normalized band responses at the same orbit. Compare the strongest score across all three templates and all tracks with maxima from 999 scrambles of nights preserving visit count per night. Flag a lead at an empirical upper tail ≤0.01. Check individual nights for leverage. Inject at offsets −50, 0 and +50 km/s and signed amplitudes ±10, ±40 and ±100 km/s. Count recovery above the 99th percentile of the original null maxima within 3 km/s in both parameters.
- **Stationary lines.** After subtracting a scaled primary comparison and its derivative terms, scan separations 12–100 km/s on both sides of zero. Use a five robust-scatter threshold in both bands at the same separation as a screening rule only. Inject at ±15, ±40 and ±80 km/s, with a 3 km/s recovery tolerance. A persistent template mismatch can imitate a secondary. No statistical exclusion follows from this diagnostic alone.

### Outcome · 14 December 2026

**No second set of stellar lines passed the [predefined tests](https://github.com/desenyon/PlanetFinder/commit/3714068).** The sensitivity depends strongly on line width and relative motion. A sufficiently faint eclipsing star can still escape this search. There is no new detection of a transit of d.

The [archive refresh](measurements/inventory.csv) recovered the Geneva CHEOPS listing, five visits with zero overlap. None of the other monitored ID sets changed. The Keck comparison-star query found eight iodine-free HIRES entries for HD 146233. We used seven [ESO comparison spectra](analysis/comparison.tsv) taken at the same nominal resolving power (140,000) as the HIP 8152 observations. They add spectral templates only. All 26 visits to HIP 8152 were already in the velocity analysis.

#### Moving and stationary companions

We divided each spectrum by a smoothed local mean and [aligned](measurements/blend_alignment.csv) the comparison stars separately in each wavelength interval. For the moving search we subtracted the mean target spectrum. We then projected out the primary spectrum and its first two derivatives to reduce sensitivity to changes in line strength, position and width. Each band and template's correlations were scaled by their scatter across visits and velocity bins. The score uses the lower of the two band sums divided by the square root of the visit count.

The largest [moving score](measurements/blend_moving_peaks.csv) was 4.71 at signed semi-amplitude −48 km/s and offset +14 km/s. The threshold was 6.42. The global upper tail was 0.22 after including the search over all three templates and all orbits. These scores are not Gaussian significances. The null assumes exchangeable observing nights within each visit-count group. Removing one night at a time gave scores of 2.18–5.10 at the selected location.

The [stationary test](measurements/blend_stationary_peaks.csv) used HD 69830 as the primary model and median absolute deviations scaled by 1.4826 outside ±12 km/s to set the background level. Its largest two-band score was 1.32. Imperfect subtraction of the primary limits sensitivity.

| Injected local flux relative to HIP 8152 | Moving, recovered out of 54 | Stationary, recovered out of 18 |
| --- | ---: | ---: |
| 0.02% | 0 | 0 |
| 0.1% | 53 | 0 |
| 0.3% | 54 | 0 |
| 1% | 54 | 0 |
| 3% | 54 | 16 |
| 10% | 54 | 18 |

[Moving injections](measurements/blend_moving_recovery.csv) and [stationary injections](measurements/blend_stationary_recovery.csv) use different stars for injection and detection. The moving grid uses the original primary projection and scale with injected spectra shifted to the nearest half km/s. Each recovery requires the largest score to pass the threshold and locate the injected parameters. These fractions describe specific cases. They are not completeness estimates for the stellar population.

A [follow-up test](measurements/blend_rotation.csv) placed the injected stars halfway between grid points, used interpolated shifts and recomputed the mean spectrum, projection and scatter. At 0.1% flux, 9 of 9 were recovered without extra broadening and 3 of 9 after adding a 10 km/s rotation profile with linear limb darkening of 0.6. At 0.3%, all nine were recovered in each version. The original null threshold was retained.

Even a complete eclipse can produce 187 ppm with a contaminant-to-primary flux ratio of about **0.019% in TESS**. The tests did not recover sources at 0.02% in the optical spectra. Color and aperture differences prevent direct conversion between those ratios. Nearly coincident lines, fast rotation, different orbital periods, eccentric motion and stars outside the fiber remain important gaps.

#### Independent astrometric checks

[Brandt's Hipparcos–Gaia catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/254/42) gives χ² = 0.05084 for constant proper motion with two degrees of freedom. [Kervella et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/657/A7) report a proper-motion anomaly of 0.61 times its error. These catalogs share measurements. Gaia DR4 gives RUWE 0.977 and no matching entries in the [eight queried tables](measurements/companion_catalogs.csv) for non-single stars and eclipsing binaries. These results provide no convincing astrometric evidence of a companion. Catalog absence cannot establish that the star is single or determine the nature of the 5.839-day signal.

#### Reproduction

Run `sh cycle4.sh` from [analysis](analysis/) with the pinned environment. The driver verifies the full spectra, retrieves the comparison stars, runs the searches and checks the results against seven compact tables. The [catalog queries](analysis/companion_catalogs.py) cache responses under raw/companions. The [verification script](analysis/cycle4_verify.py) also compares the fast correlation and orbit search to direct calculations, including a synthetic negative-velocity signal and a single-band veto. The comparison data are ESO ESPRESSO science products from programs 108.2254.001, 110.24CD.001, 0102.D-0346(A), 115.28D0.001 and 108.2254.004. Astrometric credits include ESA, Gaia DPAC, Hipparcos and CDS VizieR.

## Cycle 5 · Gaia images at different scan angles

**Question.** Can the 84 public Gaia DR4 image records distinguish an unresolved secondary from features fixed on the detector?

**Test before fitting.** Refresh public observations and literature, verify the epoch-image geometry and match transit IDs to the astrometry. Use calibrated detector coordinates and separate observing visits into two groups before testing for a sky-fixed source. Learn the primary image model from other visits. Simulate companions at multiple position angles, separations and flux ratios including the full-eclipse contrast. Compare with scrambled scan angles and measure sensitivity as a function of separation. Require consistency between groups and check for detector artifacts. Report untestable regions and any assumptions needed to compare Gaia and TESS fluxes. These images may constrain the host even if the two Gaia photometric visits near predicted transits are too noisy to test d.

### Cycle 5 · Geometry and decisions before searching

Use the calibrated 18 × 12 AF2–9 windows with zero first-set CCD processing flags, normal gates, finite geometry and a centroid used for Gaia astrometry. Work on the native pixels of a 13 × 7 patch around the nearest sample to the predicted primary centroid. Use only complete patches. Treat visits less than a day apart as one observing group and alternate chronological groups between two halves. Within each half, predict each primary image from other groups. Test a companion at a constant separation from HIP 8152 at radii of 150, 225, 300, 375, 450 and 525 milliarcseconds over 24 angles. This model best fits a co-moving companion. A stationary background star moves relative to HIP 8152 over the Gaia baseline.

Use the weaker of the two halves at each location. Flag a lead only if the best joint score has a global upper tail of at most 0.01 over 1,999 randomized rotations of the scan angles by observing group. Test secondary stars contributing 187, 500, 1,000, 3,000 and 10,000 ppm relative to the primary in Gaia G. Count recovery if the highest joint score exceeds the 99th percentile of the null maxima within 100 milliarcseconds of the injection. Inspect the Gaia DR4 source-environment results and the official residual image separately, recognizing that they use the same observations.

### Cycle 5 results · 14 December 2026

**No repeatable close companion appeared. The images cannot rule out a faint eclipsing star.** This is a host check. It provides no independent detection of the 5.839-day transit.

All 19 [inventory](analysis/inventory.py) checks succeeded with unchanged identifiers, including the public spectroscopy, CHEOPS, ExoFOP, TESS, Sky Patrol, SIMBAD and literature searches. The additional products analyzed here include the Gaia DR4 residual map and two WIYN reconstructions already listed in the archive. The [Gaia TAP](https://gea.esac.esa.int/tap-server/tap/sync) query `SELECT TOP 30 * FROM gaiadr4.gaia_source_environment WHERE parent_source_id=5140454049422547200` returned zero rows.

#### Two sets of Gaia visits

Of 84 matched records, 64 have a finite AF2 scan angle. Of 365 qualifying CCD windows, [360 have a complete patch](measurements/scan_geometry.csv) in 53 visits. The two sets contain 28 and 25 visits from 31 observing groups in total. The measured brightness peak is within 0.53 samples per coordinate of the predicted center in every complete patch.

The [window reader](analysis/gaia_windows.py) uses the [Gaia DR4 sample geometry](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_image.html) including shear and the [astrometric positions](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html). It subtracts the tenth percentile of the edge pixels and normalizes each window by its total. Within each set, the [search](analysis/gaia_scan.py) predicts each primary pixel by ridge regression on the subpixel center through cubic terms, CCD row, strip and gate. Each prediction and smoothed point spread function excludes the entire observing group being tested. The filter fits a constant background, weights pixels by inverse robust variance and reduces the weight of repeated measurements by the square root of group size.

The [strongest joint score](measurements/scan_peaks.csv) was 1.104 at 525 mas and position angle 135° east of north. The 99th percentile was 2.332 and the global rotation tail was 0.587. The scores use the spread of the rotations at each radius. Rotations preserve each group's detector structure but assume exchangeable orientations. This is a diagnostic for repeatability, not a probability that the star is single.

| Separation in mas | Recovered at 187 ppm | 500 ppm | 1,000 ppm | 3,000 ppm | 10,000 ppm |
| --- | ---: | ---: | ---: | ---: | ---: |
| 150 | 0 | 0 | 0 | 0 | 12 |
| 225 | 0 | 0 | 0 | 10 | 24 |
| 300 | 0 | 0 | 0 | 24 | 24 |
| 375 | 0 | 0 | 7 | 24 | 24 |
| 450 | 0 | 1 | 11 | 24 | 24 |
| 525 | 0 | 1 | 14 | 24 | 24 |

Each [cell](measurements/scan_recovery.csv) tests 24 on-grid locations in the same data. The linear injection includes the response of the primary subtraction while holding centering, normalization, kernel, noise weights and rotation threshold fixed. At 3,000 ppm the search recovered all 96 trials from 300 to 525 mas. At 187 ppm it recovered none of 144. These tests describe a constant relative position and Gaia G flux ratio. The TESS depth of 187 ppm sets an approximate minimum flux ratio for a total eclipse in TESS only. Different colors, source motion, off-grid locations and centroid shifts can change recovery.

#### Wider feature and independent images

The [official Gaia residual image](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_source_environment/ssec_dm_residual_image.html) is nonzero. Its [118-pixel mask](measurements/scan_official.csv) averages 329 mas west and 806 mas north of the star, 0.871″ away. Its brightest pixel lies 0.939″ away. The reflected area contains a brighter peak. The map reuses Gaia exposures and its pixels are correlated. A mask identifies a region of residual light and does not establish a source.

The [exploratory wider search](analysis/outer_gaia.py) uses 13 × 15 patches with missing pixels excluded and at least six groups per fitted column. Only six and five visits in the two sets contain the mask center in an original window. The [rotation tails](measurements/scan_outer.csv) are 0.182 and 0.269 for the center, 0.184 and 0.155 for the peak. The opposite peak has only one and zero visits, so its tails are omitted. These post hoc tests have little coverage.

The [ground image checks](analysis/scan_ground.py) cover all angles at these radii. The speckle headers do not supply a verified sky rotation. These are **radial comparisons only**.

* In the [WIYN and Gemini North images](measurements/scan_speckle.csv), both WIYN peaks fall below the corresponding nominal limits. In the Gemini 832 nm annulus from 0.90″ to 0.95″, the largest pixel is 877 ppm of the central peak against a nominal contrast of 870 ppm. Its reflected pixel is 582 ppm. A brightest pixel chosen over an annulus is not a calibrated companion flux.
* In the [Palomar Brγ image](measurements/scan_palomar.csv), subtracting a median radial profile and filtering with the central star produces two distinct local peaks above five robust scatter units in overlapping annuli. Both lie close to detector axes at offsets (35, −1) and (2, 35) pixels. Correlated diffraction structure can produce such peaks. The images do not establish a shared sky position or an eclipsing source.

#### Reproduction and next test

In [analysis](analysis/), use the pinned requirements plus `pyarrow==21.0.0`, then run `sh cycle5.sh`. Run `python inventory.py` separately to update live counts. The driver fetches [ESA Gaia DPAC row groups](analysis/scan_groups.tsv) and [ExoFOP images and curves](analysis/scan_sources.tsv) with additional entries in sources.tsv and followup.tsv. Start with an empty raw directory to recheck Gaia download hashes. Some legacy FITS headers produce padding warnings. [Verification](analysis/cycle5_verify.py) checks coordinate signs, group exclusion, injected response and all seven summaries. Independent downloads reproduced the results.

Next, test whether the Gemini red peak has the shape of a star and a counterpart in the simultaneous 562 nm reconstruction (ExoFOP file 79278, sensitivity table 79273). Establish the relative camera registration before comparing locations. If registration is unavailable, limit the inference to shape and radial sensitivity. A separate moving-background search in Gaia could test stars that shifted relative to HIP 8152 over the observation baseline.

## Cycle 6 · Gemini two-color test

**Question.** Does the 832 nm peak at detector offset (−13, −83) pixels have a stellar profile and a simultaneous 562 nm counterpart? [Lester et al. (2021)](https://arxiv.org/abs/2106.13354) list TOI 266 in Table 3 without a companion in Table 1. They fit binary fringes in power spectra. We only have a marginal pixel in a reconstruction, selected after inspecting a wide annulus.

**Test before fitting.** Use four October 2019 Gemini North binaries from Table 1 (TOIs 245, 364, 1133 and 1189) to check scales and fit relative camera orientation including parity. Require at least three calibrators with leave-one-out sky-plane differences within 0.05″ to attempt a location match. Check absolute position angles separately. If registration fails, only compare radial sensitivity. Fit each image's central star plus a local constant to candidate patches. Use a 0.85–0.95″ annulus and same-night comparison targets to assess the effect of searching over many pixels. Check recovery of simulated copies of the central star at 187 and 877 ppm and brighter levels. Retain a possible two-color lead only if the red peak passes the same-night comparison maxima and the blue fit within 0.05″ ranks in the top 1% of equivalent rotated searches. Check shape, symmetry and the effects of different colors. Neither a companion nor a nondetection alone establishes the origin of the transit.

### Additional test before examining raw power

The [Gemini Observatory Archive](https://archive.gemini.edu/jsonsummary/ra=26.21/dec=-18.4/sr=300) contains five simultaneous pairs of raw cubes for TOI266.01. Check whether the red location produces a repeatable binary fringe in the original frames. Use same-night TOIs 245 and 697 as positive checks for scale, orientation and recovery, TOI 262 as a field comparison, and the following bright stars HR 0547 and HR 0497 as additional checks. Divide the HIP 8152 cubes into odd and even sets. Filter the averaged Fourier power after removing its radial profile and look for a symmetric autocorrelation peak. Require a local maximum within 0.05″ in each set, stronger than at least 99% of equivalent rotated searches in each. A sign ambiguity of 180° is intrinsic to the power spectrum. Quantify recovery with injected cosine fringes. Treat weak control recovery as a limitation. This reuses the target exposures.

### Raw coordinate checks

TOI 245's red fringe suggests a quarter turn between reconstruction and detector. Test this and camera parity against a second same-night binary, TOI 894 (Lester et al. Table 1, false-positive section). This star is also one of the nine reconstructed comparison fields. Retain all nine and show sensitivity to excluding it. Use the raw blue frames only for a directional comparison if the camera geometry can be checked. Compare the maximum within 0.05″ of the red prediction against searches in 1° increments modulo 180°, excluding rotations whose apertures overlap the tested one. Including adjacent apertures that share the same peak would impose an artificial floor above 1%. The rotations still overlap each other, so the ranks are descriptive. Use the same convention for synthetic injections.

### Cycle 6 results · 14 December 2026

**The 0.920″ peak did not pass the two-color or raw fringe tests.** The evidence does not support identifying it as a star. Our tests remain insensitive to some eclipsing blends bright enough to produce the TESS dip. HIP 8152 d remains unconfirmed.

The 19 [public inventory checks](analysis/inventory.py) returned unchanged identifiers, including the spectroscopy, photometry and literature searches. A separate search of the [Gemini North observing night](https://archive.gemini.edu/jsonsummary/20191015/ALOPEKE) and the sky cone found five simultaneous pairs of public raw ‘Alopeke cubes for TOI266.01, program GN-2019B-Q-112. An exact search for TOI266 missed them. A bulk ExoFOP imaging query timed out. Target-specific ExoFOP records provided the reconstructions. We used the [Lester et al. preprint](https://arxiv.org/pdf/2106.13354) directly after a VizieR lookup failed.

The ten target cubes contain 5,000 exposures of 60 ms per camera. The [observing interval](measurements/gem_timing.csv) was 16.89 to 16.81 hours before the nearest predicted mid-transit after correcting Gemini UT times to barycentric dynamical time and padding the last cube to 65 seconds. The predicted half-duration is 1.66 hours. These images test the host environment. There is no in-transit measurement here.

#### Two-color test

The [alignment](measurements/gem_alignment.csv) uses the brightest peak beyond 0.25″. A calibration binary must agree with Table 1 within 0.05″ and 5° in both colors, permitting a 180° ambiguity. TOI 245's blue reconstruction failed this check. The three remaining pairs favored equal parity and a 1.22° rotation from reconstructed red to blue coordinates. Leaving out each pair in turn gave errors of 0.017–0.021″. The extra same-night TOI 894 pair agreed within 0.030″. The calibrated red axis is approximately 172.25° east of north modulo 180°.

The [profile fits](measurements/gem_fit.csv) use a 13 × 13 pixel stellar core with a free local constant. Each amplitude is relative to the central peak. Scores use the annular median and 1.4826 times the median absolute deviation. The reconstruction pixels are correlated.

* At (−13, −83) the 877 ppm red pixel gave a **503 ppm** fitted amplitude and a shape correlation of 0.41. Its mirror fitted at 422 ppm. Its score of 3.02 was below all nine [comparison maxima](measurements/gem_controls.csv), ranging from 3.23 to 9.64.
* The strongest blue fit within 0.05″ of either predicted position ranked behind or tied 73% of searches at 1° rotations around the same ring. The published blue limit there is about 13,741 ppm. A blue nondetection provides little leverage at the red peak's brightness.
* [Reconstruction injections](measurements/gem_recovery.csv) use shifted stellar cores at 72 angles and fixed background statistics. None of the 187 ppm red injections passed. TOI 894 is a known binary at a different radius and has the highest red comparison maximum. Removing it in a sensitivity check changes recovery at 877 ppm from 0/72 to 61/72. The measured red fit still fails.

#### Original frames

We reduced 42,000 frames across the two cameras, including 32,000 comparison frames. The [power calculation](analysis/gemini_power.py) subtracts a sampled median per frame, applies a Tukey edge taper and averages squared Fourier amplitudes per cube. The [fringe test](analysis/gemini_fringe.py) divides the power by an interpolated radial profile and subtracts a Gaussian smoothing with a width of two Fourier bins. It retains radii 12–87 bins, masking the central five rows and columns. The weight estimates the fraction above a flat noise floor measured beyond radius 128. An inverse transform gives a symmetric autocorrelation map. For reconstructed coordinates (x, y), raw offsets are (−y, x) in red and (y, x) in blue, up to overall sign. TOI 245's blue check uses its published separation and position angle.

The [original frame tests](measurements/gem_fringe.csv) recovered all three known red companions within one pixel of their reconstructed positions. They also recovered the two blue checks. At the candidate companion location, lower rotation tails indicate more unusual peaks.

| Camera | Odd cubes | Even cubes | Both pass at 0.01 |
| --- | ---: | ---: | --- |
| 832 nm | 0.8155 | 0.8869 | No |
| 562 nm | 0.0714 | 0.0655 | No |

Neither even set had a local maximum at its strongest point in the search aperture. HR 0547 passed the blue rank criterion on a single cube at the same detector location, another reason to avoid interpreting an isolated low rank. The halves reuse the exposures that originally selected the peak.

The [ideal simulation](measurements/gem_fringe_recovery.csv) adds a first-order cosine modulation to the inferred stellar power at 36 orientations. It holds the radial profile, geometry and weights fixed. The observed [red binary responses](measurements/gem_efficiency.csv) were only 48–66% of ideal using the published red magnitude differences. Applying the weakest measured response as a [stress test](measurements/gem_stress.csv) changed joint recovery at 877 ppm from 36/36 to **9/36**. Recovery at 187 ppm was **0/36** in both versions. These ratios depend on seeing, separation, finite image coverage and calibration. They cannot be translated into a TESS exclusion limit.

The exploratory [Gaia comparison](measurements/gem_sky.csv) applies the median angle correction of the four red binaries. Even choosing the nearer sign, the Gemini peak lies 231 mas from the Gaia mask center and 193 mas from its brightest pixel. None of the three Gaia positions produced red tails below 0.01 in both halves. This comparison assumes constant relative position.

#### Reproduction and next test

Run `sh cycle6.sh` in [analysis](analysis/) with the pinned requirements and about 3.5 GB of disk available. The [Gemini manifest](analysis/alopeke.tsv) uses archive MD5 values and the [ExoFOP manifest](analysis/speckle.tsv) uses SHA-256, supplemented by files 79274 and 79275 from sources.tsv. Credits include the International Gemini Observatory, the ‘Alopeke instrument team, the observers of GN-2019B-Q-112, ExoFOP and NASA/IPAC. All cubes and per-cube power arrays stay under raw/. Use an empty cache for a complete rebuild. A second reduction from the compressed cubes and freshly retrieved reconstructions reproduced [all ten summaries](analysis/cycle6_verify.py).

Next, test a stationary background source. Propagate the motion and parallax of HIP 8152 through each Gaia window, referencing offsets to the 2019 Gemini date. Repeat the two-group search and injection checks along the resulting trajectories. Distinguish possible field stars from co-moving companions and detector features. Continue to prioritize any newly released measurements covering a predicted transit or sampling the velocity curve.

## Cycle 7 · Stationary background and independent survey images

**Question.** Could a field star at rest in the sky explain a feature hidden near HIP 8152? Do public optical or infrared survey images include useful independent observations of the predicted transits?

**Decisions before the search.** Use the October 15, 2019 Gemini observation as the reference. Propagate HIP 8152 with Gaia DR4 proper motion and parallax, checking against the per-CCD coordinates. Hold background sources fixed in the tangent plane. Use the cycle 5 Gaia halves, primary subtraction and 13 × 7 patches. Scan an aligned square grid at 75 mas spacing out to 750 mas, adding both signs of the calibrated Gemini red peak. Require the source center inside the fitted patch in at least five distinct observing groups per half. Report the excluded area. Compare the weaker of the two half scores to the maximum over eligible positions in 3,999 group sign flips. Flag only global upper tails at or below 0.01. Repeat injections at the five cycle 5 flux ratios. Require the global maximum to pass the 99th percentile within 100 mas of the injection. Check sensitivity to off-grid sources. Results constrain only this stationary-source model.

Refresh the archive inventory and check Pan-STARRS, SkyMapper and ESO survey times at the fixed prediction with a 30-minute margin. Test for usable catalog measurements and inspect pixel quality in overlapping images. Check whether 1951 and later archival images resolve the 2019 position clear of the primary. Do not infer photometric exclusions from a saturated image or convert image counts directly to TESS depths.

### Cycle 7 results · 14 December 2026

**Pan-STARRS observed two predicted transit windows, but the target cores were unusable.** A search accounting for HIP 8152's motion found no significant stationary star in the tested region. Faint eclipsing blends remain viable.

#### Independent observations

The [inventory](analysis/inventory.py) returned the same identifiers for all 19 checks, including ESO and Keck spectroscopy, CHEOPS, TESS, ExoFOP, Sky Patrol, SIMBAD, arXiv, DataCite and Zenodo. Additional [survey searches](measurements/field_surveys.csv) found 100 Pan-STARRS warped image records, 54 SkyMapper DR4 images and 11 ESO products (VST-ATLAS and VISTA VHS). The nearest SkyMapper and ESO timestamps were 4.11 and 7.06 hours from predicted center. An initial ESO query used a wrong column name, corrected to t_exptime. A separate VizieR VHS query returned HTTP 404. The ESO products came from the ESO archive.

For the initial timing screen we treated listed MJDs as UTC with geocentric light-time corrections. We retrieved all 39 Pan-STARRS y and z warps and matching masks. The [image analysis](analysis/field_images.py) uses their TAI headers, exposure midpoints, the Haleakalā site and barycentric dynamical time. It excludes overlap with b and c. All ten close records fall inside the nominal 3.3114-hour window. The [timings](measurements/field_windows.csv) extend 420 and 357 periods before the reference epoch. They assume a constant clock. Timing errors could especially affect the near-edge points.

* Four cutouts contain no finite pixels. In the remaining six, 76–100% of the pixels within 1″ of the propagated position have the [SAT flag](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812349/PS1+Mask+Image) for saturation or nonlinearity. The mask fractions include flagged pixels whose flux is missing.
* Four catalog detections match within 1.5″ and one second of the image midpoint. All four have the [SATSTAR flag](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812465/PS1+Detection+Flags). See also [Flewelling et al.](https://arxiv.org/abs/1612.05243). These rows reuse the images.
* The [halo stability check](measurements/field_wings.csv) subtracts the median sky at 20–30″ from the median at 4–7″, scales by exposure time and image zero point, and uses finite pixels with mask bits 0–6 clear. It requires at least half of the halo annulus and more than 500 sky pixels. Other flags, seeing and scattered light can affect it. Among positive 30-second measurements there were five out-of-window and two in-window records per band. Outside transit the sample standard deviation divided by the mean was 8.0% in y and 52.5% in z. Those fluctuations overwhelm a 0.0187% transit. The halo ratios do not measure the transit depth.

#### Stationary-source search

Using the [DR4 astrometry and parallactic displacement](analysis/field_motion.py), the [projected motion](measurements/field_geometry.csv) between the first and last accepted Gaia CCDs is 696 mas. The maximum difference between the measured along-scan and modeled across-scan coordinates transformed back to the sky and the catalog prediction is 0.67 mas. The across-scan positions are calculated, so the comparison checks geometry. For each CCD we subtract that visit's tangent-plane position from the apparent geocentric position on the Gemini date. This displacement moves the template of a stationary background source. The earlier calibration, noise estimates and kernel are held fixed during injection.

The [search](analysis/field_search.py) retains 167 of 317 grid positions. The other 150 failed the minimum group coverage in at least one half. These counts describe sampled points, not continuous sky coverage. Neither sign of the Gemini peak met the requirement. The [strongest eligible location](measurements/field_positions.csv) was 300 mas east and 150 mas north. The weaker score was 1.663 against a threshold of 2.058 and a global rotation-free sign-flip tail of 0.10875. The test divides the sum of weighted group responses by their Euclidean norm. The null assumes sign symmetry and independent group flips. Shared primary fits and time-correlated errors can affect this approximation.

[Recovery](measurements/field_recovery.csv) uses the 167 accessible points and 158 interstitial positions. The [diagnostic](measurements/field_diagnostics.csv) separates threshold crossings from successful localization within 100 mas.

| Gaia G flux ratio in ppm | Above threshold | Recovered and localized | Localized with original noise scale |
| ---: | ---: | ---: | ---: |
| 187 | 0 | 0 | 0 |
| 500 | 9 | 9 | 49 |
| 1,000 | 39 | 27 | 147 |
| 3,000 | 197 | 131 | 272 |
| 10,000 | 283 | 85 | 313 |

At high injected flux the normalization increases with the signal. The largest normalized response can move away from the injection even as more trials exceed the threshold. The last column holds each position's pre-injection denominator fixed as a post hoc check. The difference prevents a reliable completeness claim. The low-flux failure persists. These simulations reuse the same exposures and do not establish an exclusion in TESS light.

#### Historical positions and reproducibility

The [DSS and 2MASS checks](measurements/field_history.csv) put the 2019 location 9.61″ from HIP 8152 in 1951, 5.80″ in 1978 and 2.99″ in 1998. We use plate dates only because the 1951 headers contain malformed times. The median sky-subtracted signal within 1.6″ of the 2019 position is 39–58% of the primary peak on the 1951 plates, 93% on the 1978 plate and 6.6–8.6% in the 1998 JHK images. The images contain substantial halo light. Plate response is nonlinear. These are pixel diagnostics without a companion flux calibration. Three overlapping 2MASS products were too close to the frame edge.

Run `sh cycle7.sh` in [analysis](analysis/) with the pinned requirements plus `pyarrow==21.0.0`. Use an empty raw directory to repeat the full download. The [fetcher](analysis/field_fetch.py) includes the ESA Gaia, STScI Pan-STARRS and DSS, SkyMapper DR4, ESO and NASA/IPAC IRSA 2MASS source queries and URLs. It checks [87 pixel arrays](analysis/field_pixels.tsv) after standardizing float format and missing values, plus Gaia byte ranges on fresh retrieval. Public survey listings can change. [Checks](analysis/cycle7_verify.py) cover motion direction, coordinate inversion, a direct injection, overlap, flags and eight tables. A second download reproduced all eight summaries.

Next, use Gaia epoch astrometry to test the two Gaia visits near predicted transit directly. Look for an along-scan photocenter change expected from an unresolved eclipsing neighbor, with out-of-window visits as controls and injections at the actual scan angles. Check which separations remain within Gaia's fitting window. A centroid shift is not expected to follow the simple flux-weighted formula for a resolved star. Prioritize any new time-resolved spectroscopy or photometry found during that search.

## Cycle 8 · Gaia position during predicted transits

**Question.** Does Gaia see a photocenter shift at the fixed transit times? Do public Gaia epoch spectra add visits or identify a problem with the two photometric measurements?

**Before fitting.** Combine AF2–9 along-scan coordinates accepted for astrometry, with normal gates and zero CCD processing flags. Require at least four usable CCDs per visit. Treat visits less than a day apart as one observing group. Use the fixed TESS ephemerides and exclude known b and c windows with a 15-minute margin. Fit a five-parameter astrometric model to out-of-transit groups. Hold out whole groups containing either d visit, including nearby out-of-window visits. Compare each in-window residual with the distribution of control residuals obtained by leaving each remaining group out of its own fit. Compare the sum of the two squared residuals to pairs of control visits from distinct groups. Flag a shift for investigation only at an empirical pair tail at most 0.01, with stability to using all astrometrically accepted AF1–9 data. Also difference each visit against its nearest retained scan within four hours when available.

Check angular leverage and use simulated eclipses at 187 ppm in Gaia G, at 10, 25, 50, 100 and 200 mas over 24 position angles. Use the same trapezoid as for Gaia photometry. Compare an ideal unresolved flux-weighted shift with an empirical image fit using other groups to learn the primary profile. Check the effect of omitting the near-egress visit. Do not treat an unresolved centroid formula as a direct measurement of separation or apply it to resolved neighbors. Cross-check the newly retrieved Gaia spectra against observation IDs and timestamps, check BP/RP crowding and coverage, and review new independent observations and literature.

### Cycle 8 spectral checks before fitting

The additional Gaia files contain 20 RVS and 66 BP/RP epoch records plus 49 crowding records. For RVS, measure relative shifts against the other spectra with a derivative fit in the published barycentric frame, test the velocity scale by injection and fit all three fixed clocks. Compare with the published velocities, counting each visit only once. For BP and RP require finite data, the same gate as the in-window observations and no low nine processing bits set. Integrate the common 8–50 pseudo-wavelength interval and compare against out-of-window spectra. Check for crowding reports and verify all listed IDs against the DR4 all-source astrometry and photometry tables. These are diagnostics from the same Gaia visits.

### Cycle 8 checkpoint

**Paused on 14 December 2026 at the user's request.** No independent confirmation or decisive falsification. Cycle 7 is the last fully reproduced cycle. The 19 public inventory searches succeeded with no changes in the monitored identifiers. The additional [Gaia DR4 spectral archive ranges](analysis/epoch_spectra.tsv) were retrieved and checked by source ID. Raw products stay local.

**Preliminary astrometry.** The [two in-window visits](measurements/centroid_visits.csv) were about 93 minutes after and 4 minutes before predicted center, in separate orbits. The [joint test](measurements/centroid_test.csv) gave a 59.3 microarcsecond residual norm against a 62.6 microarcsecond threshold. The empirical upper tail was 0.0195 with clean CCDs and 0.0938 with all accepted CCDs. Neither met the preselected 0.01 criterion. Control pairs reuse visits. Scan directions were only 19° apart modulo 180°. In the [image-fit simulations](measurements/centroid_shift.csv) a 187 ppm eclipse at 100 mas triggered the pair test about 1.7% of the time. The data have little power to rule out faint blends. The empirical image fit approximates centroid response and does not replicate Gaia's pipeline.

**Spectra and crowding.** All 20 RVS epoch spectra match existing Gaia velocity visits. The 66 BP/RP records reuse the photometry visits. Gaia lists 49 crowding records. Both predicted transit visits have such records. Six nearby entries in the all-source cross-match have at most three matched visits and spurious_class 16, the [bright-star spike flag](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html). Their flags do not prove that a neighbor exists or that every entry is false.

At the pause, the draft velocity extraction returned a median response of 1.266 to an injected unit shift. The first XP run stopped because the crowding record can be triggered by either channel.

### Cycle 8 resumed · 14 December 2026

Check the derivative against a Doppler shift of the same template. Test the full pipeline by moving each visit's spectral lines at the three fixed orbital clocks, rebuilding templates, and comparing opposite sign injections. Check the result against the published velocities before interpreting the scale. Retain negative or poorly calibrated results. Reproduce the paused astrometry and verify the corrected union of the BP and RP crowding flags.

**Result.** The three position tables reproduced from a second retrieval. The [verification script](analysis/cycle8_verify.py) checks that entire observing groups were withheld and that a one-mas displacement gives the expected sign and scale in both directions. The two in-transit scan directions are poorly separated. The pair still does not establish the host.

The [RVS extraction](analysis/epoch_spectra.py) used [Gaia DR4 epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) from 846 to 870 nm. Transit IDs match the published velocities one-to-one within 1 ms. A smoothed derivative measured against sharper template lines explains the original 1.266 response. A cubic derivative matched to the same interpolant gives 1.000. Both estimators still respond to template noise and motion in the other 19 spectra. For each method we shifted the full spectra by opposite 500 m/s sinusoids for each of the three clocks and rebuilt all templates to measure the response matrix.

[Paired tests](measurements/centroid_injection.csv) at 0.8 and 250 m/s recovered 0.99887 to 1.00006 of the input. Differencing opposite injections cancels the common noise. This tests local numerical response only. The [cubic estimate](measurements/centroid_rvs.csv) was 407 ± 283 m/s, the smoothed estimate 551 ± 309 m/s and the [published velocities](ARCHIVES.md) gave 284 ± 273 m/s. The fit excluding one deblended visit still uses all visits to construct templates. Scaled formal errors omit template covariance and systematic effects. None of these measurements resolves 0.8 m/s. No new velocities enter the planet fit.

The [BP/RP spectra](measurements/centroid_xp.csv) reproduce the 49 crowding flags using the union of both channels. At epoch −196 BP failed the processing cut and RP had no usable spectrum. At epoch −107 the BP and RP deficits were −12,887 and +4,422 ppm with robust scatters of 27,643 and 13,656 ppm across 15 and 6 controls. Crowding warnings apply to both visits. All 22 IDs matched both cached all-source tables. A fresh ESA TAP request returned a temporary outage page, so this last check used the earlier download.

**Replay.** In [analysis](analysis/) install the pinned requirements and pyarrow 21.0.0, then run `sh cycle8.sh`. To repeat the optional live cross-match, run `python epoch_crowding.py` and `python cycle8_verify.py` after TAP recovers.

## Cycle 9 · Independent infrared observations

**Question.** Did SPHEREx observe HIP 8152 during any predicted transits? Search the public IRSA holdings by sky position and check time, detector and passband, including repeated processing versions. Use the fixed period, epoch and duration with barycentric timing. Mask b and c. Inspect individual images or spectral samples, quality flags and saturation. Compare only well-matched measurements in and out of transit. Require an independent repeat at the predicted times and a reliable baseline before interpreting an infrared deficit. Check sensitivity against controls and the 187 ppm optical depth, allowing for color dependence. A single low sample cannot confirm the candidate.

**Comparison rule before measuring flux.** Apply the SPHEREx Supplement's conservative 2.5-pixel bad-pixel warning as a veto for the primary test, require complete coverage of that core and keep SOURCE alone. Compare a local empirical PSF fit with aperture photometry. Exclude b and c with a 15-minute margin. Exclude d plus 15 minutes from controls and hold out the entire UTC date under test. Compare only the same detector within one local spectral bandwidth. Remove the approximate Rayleigh–Jeans slope using flux density times wavelength squared. Require at least three control dates and coverage on both sides in wavelength. Report the nearest match and a wider diagnostic if this fails. Calibrate deficits by dropping whole control dates and injecting 187 ppm. Multiple frames from the same transit count as one epoch.

### Cycle 9 results · 14 December 2026

The [IRSA SPHEREx archive](https://irsa.ipac.caltech.edu/Missions/spherex.html) returned 281 DR1 and 132 QR3 science planes in 212 observation IDs through MJD 61232. The ObsCore and artifact queries agreed on every plane ID. We retrieved [cutouts](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/cutout_tool.html) for all 218 planes on detectors 1, 3 and 6. Their UTC FITS midpoints agreed with the archive midpoints within 0.03 seconds. We converted to geocentric BJD TDB. The low Earth orbit correction is about 0.03 seconds or less. Uncertainty in the transit clock is larger and the windows are nominal.

[Nine detector measurements](measurements/spherex_windows.csv) in six exposures covered two predicted transits. None overlapped b or c. All three July 6, 2025 frames on D1 and all three July 12 frames on D3 had OVERFLOW warnings within 2.5 pixels. One of the three simultaneous D6 frames had both OVERFLOW and NONFUNC. The [Explanatory Supplement v2.1](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp_v2.1.pdf) describes the conservative warning on p. 45. An overflow warning alone does not establish saturation.

Two D6 frames remained, 76.7 and 72.4 minutes before the same predicted center. We propagated the Gaia position, sampled the detector wavelength and pixel area maps and used the nearest [local effective PSF](https://caltech-ipac.github.io/irsa-tutorials/spherex-psf/), allowing small position errors and a constant sky. An aperture calculation used a 5–10 pixel sky annulus. The six DR1 maps were byte-identical to the corresponding QR3 maps. Of 53 clean D6 measurements, 48 qualified as controls. Each [wavelength match](measurements/spherex_matched.csv) used the median of date medians of flux density times wavelength squared on four other dates. This slope approximation cannot remove spectral features or detector systematics.

| Wavelength | Controls | PSF deficit | Aperture deficit |
| --- | ---: | ---: | ---: |
| 4.578 µm | 6 | −27,009 ppm | −15,142 ppm |
| 4.646 µm | 5 | +11,023 ppm | +292 ppm |

Negative values indicate brightening. The [held-out controls](measurements/spherex_sensitivity.csv) had 28 comparable measurements on 11 dates. Robust scatter of the date medians was 9,254 ppm for the PSF and 8,291 ppm for the aperture. RMS values were 31,317 and 12,756 ppm. The date medians use different numbers of frames and overlapping comparison sets. They diagnose sensitivity and do not give an independent-event significance. Subtracting 187 ppm of the fitted PSF from the pixels changed the median deficits by 188 and 185 ppm. The two methods share pixels. Neither resolves the predicted depth, and there is no clean second epoch. The infrared depth can differ from the optical depth.

**Replay.** In [analysis](analysis/) run `sh cycle9.sh --refresh` to repeat both TAP queries and check the archived ID digest. Reusing local cutouts needs no new downloads. The [verification](analysis/cycle9_verify.py) checks timing margins, group exclusion, wavelength coverage and pixel injection response. The full extraction and the three summary tables reproduced on replay.

## Cycle 10 · Additional archival imaging

**Question.** Can another public imager give a clean, independent view of the star or an eclipsing neighbor? A Canadian Astronomy Data Centre footprint query returned several DECam records for 30 November 2014. Count raw and processed products of the same exposure once. Check the clock against the actual header, detector footprint, saturation and bad pixels. Check the match against out-of-window frames in the same band. Require repeated events, a controlled baseline and a demonstrated sensitivity to the expected signal before interpreting any deficit. A footprint or catalog match is insufficient. Check for other independent public imaging including ultraviolet data.

### DES image test before fitting

Use the public DES DR2 tile in g, i and Y. The stack cannot time a transit. Test the two reported offsets (+4″, +2″) and (−4″, −24″) on a 2017.5 reference sky, allowing a 2″ radius for positional error. Count masked regions as unavailable. Fit a local star profile and quadratic background, then sample control locations at the same angular distance. Test simulated point sources at the brightness needed for a total eclipse in TESS, with examples one and two magnitudes fainter in the DES band. Require a five robust-scatter peak and two-band agreement for a potential source. Report both conditional detection and unmasked coverage. Coadds may overlap other public images, and the color examples cannot rule out every blend.

### Cycle 10 results · 14 December 2026

Two passes through the existing 19 monitored queries covered all entries with no identifier changes. Some requests failed during each pass. The wider [CADC query](analysis/survey_coverage.py) excluded TESS to avoid truncation. Its counts agree with an independent grouped query. [Coverage](measurements/survey_coverage.csv) includes two NEOSSat times, one CFHT time, five Gemini times and 15 SDSS time intervals, all outside nominal windows. VLASS radio coverage cannot serve as an optical transit. A lower and upper time pair is an archive label, with no guarantee of on-chip coverage.

DECam returned 578 planes at 74 distinct time pairs, only one pair in a nominal window. Eight records share the exposure prefix `c4d_141130_050051` under DES program 2012B-0001. CADC gives the same start and end at MJD 56991.2078256, about 56 minutes after predicted center. Its [data link](https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/datalink?ID=ivo%3A%2F%2Fcadc.nrc.ca%2FNOAO%3Fc4d_141130_050051_ooi_Y_v1%2Fc4d_141130_050051_ooi_Y_v1) refers to a legacy endpoint that failed. NOIRLab returned no records by exact processed filename or a four-minute time search. Header requests and wider searches timed out. The actual midpoint, footprint on active pixels and saturation in this individual exposure remain unverified. No photometry was assigned to it.

[Euclid](https://eas.esac.esa.int/) ObsCore, DR1 calibrated-frame centers within one degree and the wide catalog within 0.05° returned no matches. [HEASARC](https://heasarc.gsfc.nasa.gov/) returned two nearby GALEX planning records with zero reported visits and exposure. The Swift and XMM pointing and UV catalog queries returned no matches in the specified cones. The queries cover only the named collections and filters.

**DES DR2.** We retrieved the [DES0145−1832 tile](https://desdr-server.ncsa.illinois.edu/despublic/dr2_tiles/DES0145-1832/) and catalog. All pixels within 1″ of the star were masked in g, i and Y. A 17 × 17 pixel fit used the local star near (−48″, −47″) and excluded any masked or zero-weight pixels by rejecting the entire stamp. A quadratic local background and stars injected with random subpixel shifts test the response. The template's aperture magnitudes were 0.07–0.18 mag fainter than the catalog AUTO magnitudes.

| TESS offset | Complete stamps in each band | Maximum in g, i, Y in robust scatter units |
| --- | ---: | --- |
| +4″, +2″ | 0 of 184 | Unavailable |
| −4″, −24″ | 179 of 179 | 2.40, 1.58, 1.93 |

No catalog object falls within 2″ of either position. At the wider offset the [recovery test](measurements/des_recovery.csv) found all 1,000 simulated stars per band per magnitude for 18.78, 19.78 and 20.78 mag. None of the real peaks exceeded five times the control scatter. This disfavors a persistent point source at the wider offset under the tested colors and equal aperture throughput. The simulations use the measured PSF and fixed backgrounds, reuse grid points and omit extra photon noise. They cannot exclude arbitrary colors, large proper motion or closer companions. Legacy Surveys may use the same DECam exposures.

**Replay.** Run `sh cycle10.sh` in [analysis](analysis/) for the coverage and image checks. Pass `--refresh` to repeat TAP queries even if cached. The four DES inputs are checksum verified. [Regression tests](analysis/cycle10_verify.py) check the date grouping, masks, background subtraction, injected response and both tables.

## Cycle 11 · Same-night Keck reference stars

**Question.** Does a shift common to other stars observed on the same HIRES nights explain the signal, and do these stars support correcting such shifts? Use the full [TESS–Keck Survey velocity table](https://doi.org/10.26093/cds/vizier.22720032). Exclude HIP 8152 from every calibration. Use one median per star per UTC night, at least 20 nights per reference star, subtract its median on other nights and limit its robust scatter to 10 m/s. Use nights with at least five distinct comparisons. Split the stars into two deterministic groups and test whether their independent estimates correlate across nights. Compare with 10,000 shuffled night assignments. Require a positive association with one-sided permutation fraction below 0.01 and reduced scatter for held-out stars before recommending any correction.

Compare original and corrected velocities on identical nights, keeping the three orbital clocks fixed. Examine the estimated reference signal itself at those clocks. Include a stricter scatter selection, bootstrap reference stars, and show the combined result with the existing ESPRESSO observations. No additional velocity of HIP 8152 is implied. Do not select any correction based on an improved candidate amplitude.

### Cycle 11 diagnostic after the initial fit

The full nightly subtraction increased the scatter for most held-out stars. Its apparent benefit for the candidate also changed when tightening the reference cuts. Keep the original fit. To distinguish sampling from reference selection, compare both estimates on the same 29 nights, then split the **uncorrected** Keck series by reference coverage (under five, at least five in the broad panel only, and at least five in both panels). Use all 94 velocities and the original Keck-only nuisance fit to partition the candidate's weighted evidence. Test differences with stratum intercepts and two extra amplitudes while retaining b and c. The groups were identified in this run. This is an exploratory heterogeneity check.

### Cycle 11 results · 14 December 2026

A fresh [TKS XX](https://doi.org/10.26093/cds/vizier.22720032) download gave 9,204 survey rows. The 4,739 HIRES entries with valid velocities span 86 stars. The full table includes exactly the same 94 usable velocities of HIP 8152 as the target query. No APF velocities of HIP 8152 appeared. These 94 Keck visits occupy 94 distinct UTC dates. Earlier uncertainty checks used integer BTJD, which can split or combine observations around noon UTC.

**Nightly calibration failed the transfer test.** The [reference split](measurements/keck_reference_stars.csv) used sorted, alternating stellar identifiers and at least two stars per side. At the 10 m/s scatter limit the 42 comparison stars showed a positive correlation of 0.185 across 213 nights, permutation fraction 0.0035. Full subtraction improved only 9 of 42 held-out stars. Their median standard deviation ratio after versus before was 1.066. The 5 m/s selection gave 16 stars, correlation −0.128 across 63 nights and median ratio 1.133 for the 12 with enough held-out dates. Each held-out test required at least ten dates with five other stars. Stellar variability, seasonal sampling and different planet populations can affect the correlations. Permuting dates ignores serial correlation. We retain the original velocities.

| Identical Keck subset with all 26 ESPRESSO visits | Original K, m/s | Trial subtraction K, m/s |
| --- | ---: | ---: |
| 74 Keck dates, broad comparisons | 0.65 ± 0.33 | 0.91 ± 0.35 |
| 29 Keck dates, strict comparisons | 0.47 ± 0.37 | 0.47 ± 0.39 |

[Trial fits](measurements/keck_reference_fit.csv) refit the per-instrument jitter. Formal errors omit uncertainty in the common shifts. Resampling whole reference stars 2,000 times, retaining replicates with at least one comparison on every selected date, gives 0.17 and 0.13 m/s scatter in their respective projections on the combined fit with fixed weights. On the [same 29 Keck nights](measurements/keck_reference_overlap.csv) the reference estimates alone project to −0.25 and +0.71 m/s. This disagreement cautions against assigning either subtraction physical significance.

The 29 dates have 37% of the Keck-only amplitude information, yet contribute −0.066 m/s to its overall +0.992 m/s best fit. The 45 dates with broad comparisons only contribute +0.619 m/s and 20 sparse dates contribute +0.439 m/s. These [additive contributions](measurements/keck_reference_sampling.csv) use the residuals of velocities and the candidate sine against b, c and a common offset. Fitting independent group amplitudes with separate group offsets gives F(2,86) = 1.27, nominal tail 0.29. This exploratory check uses fitted weights and independent errors. The differences neither establish a common instrumental origin nor demonstrate a stable planetary amplitude.

**Replay.** From [analysis](analysis/) run `sh cycle11.sh`. The full survey table is checked by content digest after removing the dated VizieR preamble. The separate HIP query changed its request timestamps only. [Checks](analysis/cycle11_verify.py) reproduce four tables, match the original Keck fit, verify removal of the held-out date, and recover an artificial common shift in simulated control stars. Both cached and freshly downloaded VizieR tables passed.

## Cycle 12 · Keck spectra during predicted transits

**Question.** Do the spectra taken within transit show a reproducible change in stellar absorption lines, or reveal a different eclipsing source? Published BJDs select three HIRES visits in separate cycles, on 2019-08-24, 2020-09-30 and 2021-09-27. Recompute the intervals from Keck headers and check b and c. Seek [KOA public HIRES spectra](https://koa.ipac.caltech.edu/UserGuide/HIRES/extracted.html), raw files and any accompanying exposure-meter or guider time series. The archive cautions that its automatically extracted spectra are browse products. Verify wavelength and continuum stability using out-of-window exposures matched by instrument settings and observing conditions. Avoid the iodine region, atmospheric lines and activity-sensitive cores. Use the three event dates as one fixed group, test matched out-of-event groups, and inject simulated line changes at the observed noise level. Establish sensitivity before interpreting a signal. A flux-normalized spectrum cannot measure an achromatic 187 ppm dip. A line signature or a quiet control test alone cannot establish the planet.

### Cycle 12 measurement rule

The three visits all used the C2 slit and 3 × 1 binning. Use other visits with the same slit and binning. Individual red orders have missing samples and unreliable errors. Use the five consecutive blue orders starting near 4364, 4418, 4474, 4531 and 4590 Å. Restrict the fit to the inner 2,400 pixels of these orders, avoiding iodine and the Balmer cores. Use only positive finite error pixels. Align each observation to a control spectrum, allow local continuum, velocity and width differences, and estimate the fractional change in line depth. Use a median over orders, require at least three usable orders and examine two disjoint wavelength subsets. Mask the b and c windows and a 15-minute buffer around each transit including d.

The test is sensitive to loss of a featureless contaminating continuum. An eclipse removing 187 ppm of such light would deepen the primary's normalized lines by roughly 187 ppm if the lost fraction is the same in the blue. An ordinary on-target transit need not give this signature. Compare with date triples matched by observing season, airmass and barycentric velocity. Report dispersion, sign and response to artificial line deepening. Require a repeat in all three visits and both wavelength subsets, with a one-sided empirical tail below 0.01 before investigating any continuum-loss interpretation. Reused control dates limit the interpretation of tails.

### Cycle 12 results · 14 December 2026

**Three Keck spectra cover three separate predicted transits.** [KOA](https://koa.ipac.caltech.edu/) lists 85 iodine visits with a C2 slit and nine with B5 among the 94 previously used velocities. The C2 products provided 85 blue MAKEE flux files and 84 error files. The 2019-11-21 observation lacks its blue error file. We checked every available flux header against KOA identifiers, exposure times and start times, converted UTC at Maunakea to BJD TDB, and checked the entire exposure. None of the three overlaps a b or c window. These are new measurements of spectra already counted in the velocity analysis.

| [Exposure](measurements/hires_windows.csv) | Orbit | Seconds | Minutes from predicted center | Change in line contrast, ppm |
| --- | ---: | ---: | ---: | ---: |
| HI.20190824.50494.fits | 57 | 500.1 | −7.85 | +10,618 |
| HI.20200930.46656.fits | 126 | 630.6 | +61.26 | −4,874 |
| HI.20210927.46498.fits | 188 | 614.2 | +8.17 | +1,323 |

Positive changes indicate deeper stellar absorption relative to the local continuum. The table uses the October 2019 reference. We normalized each order with a smooth curve through local upper quantiles. The [line fit](analysis/hires_lines.py) uses a correlation peak to register spectra, followed by a cubic continuum correction, template depth, slope, slope variation across the order and curvature. The last three terms approximate small velocity and width changes. We used orders with at least 85% positive flux and valid errors in the central interval, requiring 1,500 retained pixels and residual scatter below 8%. The two groups split before the order starting near 4,474 Å. Each comparison required coverage in both groups. The fitted apparent shifts plus the expected Earth-motion correction scattered by about 28 km/s across controls. Absolute wavelength registration is unreliable. The test relies on local pixel alignment and cannot supply precision velocities.

For each template 73 dates passed, including the three tests. Each test used eight other dates in the same calendar year, ranked by the sum of squared differences in barycentric velocity, airmass and time scaled by 10 km/s, 0.25 and 45 days. We subtracted the median of each matched set before averaging across transits. The 512 possible control triples reuse only 24 observations. The [comparison statistics](measurements/hires_contrast.csv) are descriptive.

| Reference | Mean contrast change | Control scatter | Positive visits | Upper tail | Median response to 187 ppm |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20 October 2019 | +2,355 ppm | 12,666 ppm | 2 of 3 | 0.513 | 191 ppm |
| 19 August 2019 | +2,118 ppm | 12,286 ppm | 1 of 3 | 0.478 | 187 ppm |

Neither template nor either wavelength subset shows consistent deepening. Injecting a small loss of featureless continuum before normalization tests the sign and response with common noise. The empirical scatter is more than 65 times the injected scale. Stellar blends have their own absorption spectra and may be much fainter toward the blue. The result cannot exclude them or detect an achromatic transit. Repeated checks with two references use the same visits.

**Auxiliary photometry.** The [KOA TAP](https://koa.ipac.caltech.edu/TAP/sync) query `select min(mjd_obs) from koa_guider where currinst='HIRES'` gave MJD 60213.19 (26 September 2023). There were no guider matches in the field (RA 26.14°–26.27°, Dec −18.46° to −18.34°) or in the three exposure windows. HIRES exposure-meter columns give accumulated counts, a weighted midpoint and flags. We found no time series in these products.

**Replay.** Run `sh cycle12.sh` in [analysis](analysis/). The [download script](analysis/hires_fetch.py) checks the digest of 169 blue products. The [verification script](analysis/cycle12_verify.py) checks timing, injection sign and scale, held-out references and reproduction of both tables. The Keck Observatory Archive is operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute.

## Cycle 13 · Further independent high-cadence imaging

**Question.** Can older infrared staring observations or incidental high-cadence spacecraft images supply a time series independent of TESS? Search Spitzer Heritage Archive IRAC observations, including subarray products and serendipitous pointings. Cross-check JWST footprints and time-series holdings. Look for public guide-star and parallel observations absent from target-name searches. Include the star's proper motion, verify time scales, detector coverage, saturation and dead time before measuring flux. Use spacecraft-specific barycentric timing for distant observatories. Require a local out-of-transit baseline, stable comparison pixels, control phases and a demonstrated response to simulated dips. Keep the fixed ephemeris primary and account for timing uncertainty when extrapolating. Record unavailable queries separately from verified empty results. Continue to monitor new independent velocities.

### Cycle 13 · Checks for incidental coverage before fitting

Use the Spitzer Heritage Archive via IRSA SIA and the ESA IRAC footprints. Use MAST, ESA JWST and Hubble footprints, and the MAST JWST fine guidance sensor archive. Test positive controls on known populated fields. Match individual GALEX visits if a MAST record combines multiple dates. Cross-check the individual WISE, 2MASS and SPHEREx exposures returned by IRSA against earlier observations. Do not count different files from one exposure as repeats.

The public Hipparcos photometry annex provides an older independent time series. Test HIP 8152 at the frozen period, epoch and 3.311398 h duration, using published barycentric times. Start with quality flags zero, then check a secondary sample allowing only reductions based on a single consortium. Check for overlapping windows of b and c, use a constant baseline and the fixed trapezoid, and fit a signed depth. Propagate the formal TESS timing covariance back to each measurement, and check the effect of uncertainty on coverage and sensitivity. Use alternate orbital phases as controls and inject 187 ppm. Require repeat events with consistent sign, an empirical one-sided tail below 0.01 and stable support across quality cuts and timing errors before considering any positive interpretation. Do not optimize an old transit time using the measured flux. Check the Tycho epoch annex and the ESO NGTS light-curve catalogs as well.

### Cycle 14 · Independent FEROS spectra

The ESO archive lists two reduced spectra of BD−19 302. Before measuring a velocity difference, match both products to the raw FEROS visits and the commanded position of HIP 8152. Check the wavelength frame, timing and barycentric corrections independently. Use the shift from the first to the second visit, subtract the fixed b and c prediction and compare with the 5.839-day model at the published-velocity amplitude. A constant FEROS offset cancels in the difference.

Fit independent wavelength intervals against a high signal-to-noise ESPRESSO template of the star, allowing for resolution and continuum differences. Check a broad velocity range for misidentification. Split the primary test into 420–500 and 500–570 nm. Measure formal precision, scatter across wavelength blocks and recovery of injected shifts. Compare separate templates. Require the predicted sign and scale, consistent bands, sensitivity to the predicted signal and a separation from zero of at least three standard errors after allowing for calibration uncertainty for even a supporting detection. Two visits alone cannot demonstrate periodicity.

### Cycle 13 results · 14 December 2026

**Historical photometry.** The [ESA 1997 Hipparcos and Tycho epoch annex](https://vizier.cfa.harvard.edu/ftp/cats/I/239/epophot/ReadMe) contains 108 records for HIP 8152 and 164 for TYC 5855-2286-1. The two instruments shared a satellite and often measured the same events. Only one of 89 unflagged Hp points landed in transit. The [linearized magnitude fit](measurements/legacy_epochs.csv) gave −28,789 ± 33,579 ppm in equivalent depth units. Allowing single-consortium measurements gave two events and −44,089 ± 19,035 ppm. Neither event was dimmer than the baseline. These differences are comparable to the noise. Both Tycho bands also sampled two events, with errors above 177,000 ppm. Tycho’s detection censoring makes a precise mean particularly uncertain.

Published barycentric dates use JD − 2,440,000. We subtracted 17,000 days without a second light-time correction. No selected point overlapped a nominal b or c window. We fitted a constant and a signed trapezoid to magnitudes using the small-depth conversion, inflating errors for excess scatter. A 187 ppm flux injection shifted each fit by 187.02 ppm, a numerical check. The unflagged one-sided control tail was 0.739 across 359 eligible offsets. The TESS linear clock extrapolates to 50–55 minutes of formal uncertainty. Only 14.3% of 4,096 correlated draws covered multiple unflagged events. None gave a positive 3σ fit. Timing variations, selection effects and correlated noise could further affect these diagnostics. The historical data cannot resolve the predicted depth.

**Exposure audit.** The [IRSA Spitzer Heritage Archive](https://irsa.ipac.caltech.edu/SIA) returned zero records in a 36″ radius, with a positive control at HD 209458. [ESASky](https://sky.esa.int/esasky-tap/tap/) returned no intersecting IRAC, JWST or Hubble images. [MAST](https://mast.stsci.edu/) returned no nearby HST or JWST pointings or matching JWST guide stars. A guide-star control in the Large Magellanic Cloud returned records. Two [ESO NGTS catalogs](https://archive.eso.org/tap_cat/) and the NGTS footprint query gave no matches. These are archive-specific limits. We discarded a timed-out MAST footprint request and maintenance responses from legacy ESA services.

Two MAST GALEX groups resolve into [three separate visits](measurements/galex_epochs.csv) with positive effective exposure at the proper-motion-corrected target pixel. The closest midpoint missed by 47.52 hours. We used the entire elapsed interval, including six seconds beyond the listed live time for the 2011 visit. For these and the other near-Earth images we converted UTC to geocentric BJD TDB. Spacecraft displacement from Earth affects these checks by much less than one second.

The [image screen](measurements/image_epochs.csv) counts products and distinct starts separately. Even with a three-standard-error clock margin and half the exposure span, no short 2MASS, early WISE, VHS or VST-ATLAS product was close enough. Nearby pointings need not include the star. All seven in-window NEOWISE starts matched earlier observations within 3.89 s. A 7.2″ IRSA search turned up an additional SPHEREx detector for an existing exposure. The propagated position on 2025W27_2A_0688_3 D4 is only 0.084 pixel inside the edge, with the overflow flag set in its core. It fails both cycle 9 quality tests. No new usable transit was found.

**Replay.** Run [cycle13.sh](analysis/cycle13.sh) in the analysis directory. The script retrieves indexed compressed members of the annex, checks availability and positive controls, inspects the GALEX exposure maps and SPHEREx cutout, then compares all three summaries. The [live inventory](analysis/inventory.py) also returned unchanged results on all 19 checks, including literature, DOI and velocity searches.

**FEROS calibration check.** [ESO release notes, pp. 2–5](https://www.eso.org/rm/api/v1/public/releaseDescriptions/94) identify air wavelengths, a dummy error field, and a known low-precision barycentric correction applied to the data. Replace that correction using the target and exposure midpoint. Both associated archives include simultaneous ThAr+Ne spectra. Before examining differential velocities, check isolated, unsaturated-looking lamp lines in the same two bands for a common shift and wavelength trends. Compare estimates with and without a differential lamp subtraction. The other fiber has its own wavelength solution, so treat this as a systematic check only. Compare its shift to the expected change for a topocentric lamp and for a lamp artificially shifted with the observer correction. Require a consistent reference frame before interpreting any drift.

**FEROS primary failure and recovery test.** The first standard spectrum correlated with the ESPRESSO template at 0.885. The second gave only 0.045. Its object-fiber calibration accepted 281 of 476 lines, versus 808 of 815 for the first. Wavelength-dependent mismatches invalidate velocities from the standard pair. In contrast, native detector orders from the two dates have strong near-zero-lag correlations. Recover the first visit's pixel coordinates from its own archived resampling, without using stellar line positions from the second visit. Transfer that mapping to both native extractions and apply the separate physical barycentric corrections. Use the second fiber to measure differential drift at fixed pixel coordinates. Test for band disagreement, incomplete cancellation and a dependence on the template or extraction. Treat all such estimates as exploratory. Do not add a velocity point to the joint fit.

### Cycle 14 results · 14 December 2026

**Two independent visits, insufficient velocity precision.** The predicted change between 1 and 3 November 2024 is −2.038 m/s from b and c together and −0.323 m/s from d. The [FEROS comparison](measurements/feros_pair.csv) after subtracting lamp drift and the two established planets is **−22.5 m/s with a formal error of 24.3 m/s**. The predicted signal is only 0.013 times this error. Even perfect transfer of the lamp correction would leave zero and the candidate indistinguishable. We exclude the pair from the joint fit.

**Identity, timing and calibration.** Both [products](measurements/feros_visits.csv) name BD−19 302 and match the parent files, commanded coordinates and ESO program 114.27SJ.001. The archive coordinates are offset by about 100″. This is consistent with the warning in the [FEROS release notes](https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.2024-12-05T13:00:33.963&eso_download=data_documentation). Using the telescope location and exposure midpoints, we compute BJD TDB and replace the original correction once. The differences from the header values are +162.3 and +160.2 m/s. The change in this correction alone exceeds the signal. Neither visit was during transit.

**Why we rejected the standard reduction.** A ±120 km/s cross-correlation against the first ESPRESSO template gave a weak peak on the second night. The calibration-line RMS rose from 0.00576 to 0.02680 Å. The companion fiber retained 754 lines on that night. In the two independently wavelength-calibrated lamp spectra the median displacement was +162 m/s, much closer to zero than the −967 m/s expected from applying the stellar barycentric change to a stationary lamp. Residuals differ across wavelength. We used these separately calibrated lamps only to check the frame.

**Exploratory estimate from the original pixels.** We matched the first visit's uncorrected detector sampling (extraction 1041) to its own rebinned orders (1083) by local correlations and fourth-order polynomials. We transferred this one scale to both flat-fielded extractions (1051), assigning the correct barycentric correction to each. We kept the middle 80% of each order. Initial fits failed in faint regions with many negative pixels. The revised test requires at least 200 pixels per interval and at most 10% nonpositive samples in either visit. It retains negative fluxes when fitting residuals. The median correlation per interval with the stellar template was 0.880 and 0.776, respectively. These local correlations differ from the initial full-spectrum scan.

We fitted 81 intervals up to 25 Å wide across 15 orders, with a continuum polynomial and background in each. ESPRESSO air-wavelength templates were smoothed to resolving power 48,000. In the unrebinned comparison fiber (1042), 382 isolated lamp features gave −618 m/s using the median of per-order medians. The stellar shift before this subtraction was −642.6 m/s. The lamp and object fibers have different optics. Their motion need not match at the required level.

| Control | Residual after b and c (m/s) | Formal error (m/s) | Order bootstrap scatter (m/s) |
| --- | ---: | ---: | ---: |
| 420–500 nm | −12.25 | 38.33 | 38.23 |
| 500–570 nm | −25.11 | 31.45 | 27.15 |
| Both bands | −22.52 | 24.31 | 20.83 |
| Second ESPRESSO template | −21.68 | 24.32 | 20.57 |
| No flat-field division | −13.48 | 23.85 | 22.43 |

Formal errors use the residual RMS and the velocity derivative after projecting out the continuum. We resampled whole orders 10,000 times with their lamp measurements. Neither uncertainty includes a common calibration error. Shifting the fitted stellar component on the second night by −100 and +100 m/s recovered −96.9 and +97.6 m/s. A noiseless synthetic spectrum recovered the small predicted shift. These checks measure the response of the estimator. They do not establish sub-m/s accuracy on the star.

**Replay.** Run [cycle14.sh](analysis/cycle14.sh) in the analysis directory. Both cycles 13 and 14 reproduced their saved tables after fresh anonymous downloads. Based on data obtained from the ESO Science Archive Facility with DOI [10.18727/archive/24](https://doi.eso.org/10.18727/archive/24). The supplementary order and lamp products are linked by [ESO DataLink](https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.2024-12-05T13:00:33.963).

## Cycle 15 · Independent wide-field photometry

**Question.** Are there southern high-cadence survey light curves missing from the NASA time-series tables? Check native SuperWASP, KELT, HATSouth and Evryscope holdings, survey field mosaics, literature supplements and mirrors. Search using the propagated position and aliases. Check whether a public release actually includes this latitude and magnitude. Use positive control fields and separate non-public or failed endpoints from empty matches. Recheck the literature and the velocity inventory for new observations.

If there is coverage, verify a unique host, timescale, blending, saturation and the number of independent nights before fitting. Keep the TESS clock and profile fixed, exclude b and c and fit local or nightly baselines. Test comparison stars, time shifts, block resampling, injected 187 ppm dips and individual events. Require a stable positive depth across multiple nights and a one-sided control probability below 0.01 before treating a result as supporting evidence. Test whether neighboring eclipses or survey aliases provide a better explanation.

### Cycle 15 · Check the two resolved field stars

The 90″ TIC and Gaia DR3 cones each contain HIP 8152 and two fainter objects. Test whether an eclipse on either catalog neighbor can produce the measured signal. Before measuring the response or neighbor time series, freeze these tests.

1. Propagate relative positions from the Gaia epoch to each TESS sector. Use the existing calibrated pixel response, a fit to the target image and the actual photometric masks. Compare the total disappearance of each star against 187 ppm and the 103 ppm three-error lower depth. Stress-test both the positioning and the brightness assumption. Evaluate each sector separately. This test is conditional on the model of the light reaching the aperture.
2. Seek independent Gaia DR4 epoch photometry of both stars. Check for matching times and fit the same fixed transit clock and b/c masks, including a numerical eclipse injection. A deep eclipse in a neighbor could be obvious even if Gaia cannot detect a shallow transit on HIP 8152. Check time coverage, edge events, non-detections and depth errors. Disappearing stars can drop out of a catalog, so missing measurements cannot be treated as evidence against an eclipse. Do not generalize the result to uncataloged objects.

**Boundary check.** The saved TIC search also lists a substantially brighter star at 90.12″. Extend the response test to all 31 other catalog entries. Use TIC J2000 coordinates with proper motion, the exact sector aperture and crowding correction, ±2″ registration shifts in each coordinate and a twofold increase in neighbor flux. Treat the finite support of the response as a limitation. Inspect Gaia time series for the three closest neighbors, including the boundary star. Test a 10% eclipse injection and phase controls. These checks use only public observations.

**Direct pixel test prompted by the boundary neighbor.** TIC 164767176 can contribute hundreds of ppm if it disappears in sectors 107 and 108. Its Gaia fitted depth is below 1%, as are the fitted depths for both closer neighbors. Before fitting the TESS pixels, test the three locations jointly with HIP 8152 using the same fixed clock, flux differences with local motion and slope removed, and separate calibrated pixel responses. Include a constant sky difference. Fit amplitudes freely, check whether a 187 ppm change in the aperture can be assigned to a neighbor, and inject this change into the pixel differences. Report rank, uncertainties from event variation and coverage near cutout edges. Do not count this as independent of TESS. A result conditional on throughput, unmodeled sources, or a fixed phase is not an unconditional exclusion.

### Cycle 15 results · 14 December 2026

**The three nearest catalog neighbors are poor explanations.** They lie roughly 66–90″ from HIP 8152. At the fixed clock, [Gaia G](measurements/neighbor_epochs.csv) sampled two predicted events on each neighbor. One visit remained on the flat part of the transit under three formal timing errors. The other fell close to egress. All four stars appeared slightly fainter on average at these phases. Neither the neighbors nor the host met the phase-control criterion. The simultaneous observations share calibration conditions. We cannot treat these small changes as independent detections.

| TIC | Gaia G depth ± error (%) | Maximum complete eclipse in a TESS aperture (ppm) | TESS aperture contribution from the pixel fit (ppm) |
| --- | ---: | ---: | ---: |
| 164767175 (HIP 8152) | 0.079 ± 0.090 | Host | 162.06 |
| 164767177 | 0.421 ± 1.409 | 85.61 | 1.64 |
| 632497894 | 0.818 ± 0.490 | 82.02 | 0.07 |
| 164767176 | 0.467 ± 0.207 | 557.95 | −0.31 |

**Geometric dilution.** The [aperture simulation](measurements/neighbor_response.csv) propagated TIC positions and proper motions, taking missing motions as zero. We applied the calibrated response and observed masks in all five sectors. Even a total eclipse of any of the other 28 entries contributed at most 87.36 ppm at nominal brightness. For TIC 164767176, the additional bright object just outside the 90″ search, the nominal maximum implies a required eclipse of at least 33.5%. Doubling its brightness and testing nine positions including ±2″ on each axis raises the maximum contribution to 1,387.49 ppm. That still requires a 13.5% eclipse to produce 187 ppm. A gray, repeatable event of this depth with the candidate duration is inconsistent with the available Gaia measurements. The near-center observation of this star was only 0.43% below its median. The result assumes similar G and TESS eclipse fractions. Very different colors, narrow eclipses, timing changes and catalog incompleteness limit the comparison.

**Gaia checks.** The three neighboring sources add 182 Gaia records. We verified source IDs and mean brightness, used the host's quality and b/c cuts, converted TCB times to BJD TDB and fitted each star separately with a constant and the fixed trapezoid. Both target visits had matching neighbor times within two minutes. The two smallest one-sided phase tails were 0.0107 and 0.0110. The tests are correlated and partly sampled. Adding a 10% eclipse to the observed points recovered the full change. The injection cannot test catalog dropout or observation scheduling.

**Direct TESS check.** The [pixel model](measurements/neighbor_pixels.csv) fitted four source amplitudes and a sky level in each difference image. It used 20 events with a local time slope, background and pointing corrections. For HIP 8152 we get **162 ± 37 ppm** after scaling the photon and pipeline uncertainties for event scatter. Grouping errors by sector gives 43 ppm, estimated from just five sectors. Sector 3 was especially noisy at −2 ± 219 ppm. The fit assumes one of four catalog positions and uses the original TESS events. It cannot distinguish the target from a closer unresolved companion. The full-period search and the different position estimates in [earlier analyses](ARCHIVES.md) remain relevant.

For all neighbors the image captured at least 63% of the modeled profile. Adding a 187 ppm aperture contribution to any single location recovered 187 ppm there by construction. Repeating the injection with ±2″ shifts on both axes gave a range of 139–249 ppm for the three neighbors. This is a test of spatial discrimination. Some neighbors are too faint to produce the simulated signal. The response has finite support and does not model arbitrary scattered light, detector artifacts or uncataloged objects.

**Survey and literature checks.** The [catalog table](measurements/widefield.csv) records the 72″ searches and control counts. Expanding to 1° returned no records in the [NASA KELT](https://exoplanetarchive.ipac.caltech.edu/docs/KELT.html) and [SuperWASP](https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASPMission.html) tables or the [CERIT WASP archive](https://wasp.cerit-sc.cz/). Positive controls returned records in each service. The [VeSPA 6 export](https://doi.org/10.5281/zenodo.14937227) contains 255,615 entries for 151,652 distinct identifiers. The closest variable is 1,124″ away. See also [McMaster et al.](https://doi.org/10.3847/2515-5172/ac2de8). The WASP DR1 search used data provided by the WASP consortium (Butters et al. 2010) and computational resources supplied by e-Infrastruktura CZ (e-INFRA CZ LM2018140), supported by the Ministry of Education, Youth and Sports of the Czech Republic.

No [VizieR](https://vizier.cfa.harvard.edu/) match was returned within 180″ in the listed Evryscope, KELT, VSX, ATLAS, Gaia eclipsing binary, ASAS-SN variable or TESS eclipsing binary catalogs. The [43-TOI Evryscope rotation study](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/162/147) omits TOI 266. These subsets do not establish that the surveys never observed this position. Control counts for VizieR use a 1° radius with a limit of 10 rows. The TAP registry searches timed out and OpenAlex rate-limited discovery queries. We used the Harvard mirror, DataCite, arXiv and Zenodo. The [HATSouth published data](https://hatsurveys.org/data.html) focus on their confirmed systems. Its general server was unreachable. The [HATPI light-curve portal](https://hatpi.org/data/lightcurves) and [API](https://hatpi.org/data/api) require an account. No account was used. Searches for HATPI releases in [DataCite](https://api.datacite.org/dois?query=HATPI) and [Zenodo](https://zenodo.org/api/records?q=HATPI) did not identify a downloadable time series for this target.

**Replay.** Run [cycle15.sh](analysis/cycle15.sh) in the analysis directory with PyArrow 21.0.0. The catalog, response and Gaia tables reproduced from newly downloaded inputs. The script verifies the shared Gaia epoch file by its existing row-group checksum and retains just four stars locally. This work uses public data from ESA Gaia and DPAC, NASA TESS, MAST and the cited survey archives.

## Cycle 16 · Check shared brightness changes in Gaia

**Question.** Is the weak same-sign change seen in the Gaia field shared by comparable stars at the same visit times? Use the public Gaia DR4 epoch photometry partitions to identify matched reference stars. Select by visit overlap, magnitude and outside-window scatter alone. Keep HIP 8152 and its three nearest catalog neighbors out of the reference ensemble. Hold out comparison stars and dates, account for acquisition mode and scan direction when possible, and use a common-mode correction only if it improves held-out precision. Fit the original fixed profile, inject 187 ppm signals through the full procedure and report timing and phase controls. Distinguish a field effect from a stellar dip. Retain the raw result if the reference test fails. Two Gaia visits still cannot establish a new planet. Continue to check for independent observations, especially precise new spectroscopy and public light-curve releases.

### Cycle 16 · Comparison design

Use the Gaia epoch photometry row group containing all four stars. Decode the field of view and onboard time from the transit identifier. Three pairs of HIP 8152 records are separated by milliseconds. Collapse records within five seconds and match comparison measurements in the same field of view within 120 seconds. Keep positive fluxes with finite positive errors and at least five G observations. Average repeated records without a precision bonus. Use days with gaps greater than one day as separate scan groups. Exclude nominal b/c transits with a 15-minute margin. Hold out all scans within four hours of the candidate phase and reserve every third remaining group for testing.

Choose comparison stars using only the other visits. Require eight usable training crossings and use bins 9–13, 13–17 and 17–20.5 G. Exclude the four target stars and remove the noisiest quartile within each bin using training scatter. Reserve a deterministic third of eligible stars for validation. Use a median visit correction across at least five training stars and compare against zero correction. Report the same-row and identical acquisition-flag medians when supported. Use exact gate and scan-angle information for the host where available. Treat a shifted instrumental baseline as a competing explanation.

Require a reduction in held-out median absolute residual and clipped RMS on the comparison stars, with a positive lower 95% bootstrap bound on the improvement across scan groups and adequate reference coverage at both predicted transits. Check host errors away from transit too. Retain uncorrected results when these checks fail. Compare like-for-like samples. Keep signed fits, phase controls, 187 ppm injections, timing errors and the effect of acquisition and scan terms separate. Do not choose a correction on the basis of the depth it produces.

### Cycle 17 · Archival spectroscopy under a survey identifier

SIMBAD also lists RAVE J014450.3−182403. Search public RAVE products, repeated visits and overlapping stellar surveys using the propagated position and 2MASS and Gaia identifiers. Match spectra by target and observation date across releases. If multiple epochs exist, compare their relative velocities with the frozen three-orbit prediction and examine sensitivity to a stellar binary. If only one exists, do not give it orbital weight. Compare its velocity against a modern absolute velocity only after checking conventions and allowing for instrument zero points. Check spectral quality, timing and how large an alternative companion signal could escape the measurement. Treat catalog pipeline duplicates and changes of reference frame explicitly.

### Cycle 16 results · 14 December 2026

**Gaia G after grouping simultaneous records gives 774 ± 918 ppm.** The 187 ppm TESS prediction and zero remain consistent with the [photometry](measurements/gaia_field_fits.csv). The positive tail was 0.251 across 194 eligible offsets. In 4,096 draws from the TESS clock covariance, 85% retained both crossings in transit and none produced a positive three-standard-error detection. The first measurement sits 1.55 hours past the predicted center, close to egress.

**Reference field.** Three pairs of target records separated by milliseconds reduced 66 catalog measurements to 63 detector crossings. We retained 62 after the b/c mask. The [Gaia transit identifiers](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) give the field of view, onboard time and CCD row. The two predicted events fall on different rows at scan angles +131.3° and −67.8°, with median gates 9 and 8. We used the [public epoch photometry](analysis/gaia_groups.tsv) in the same row group as the target, joined to the host astrometry. The live documentation returned a maintenance page. The transit identifier convention is also documented in the previously retrieved DR4 RVS data model.

The [comparison test](measurements/gaia_holdout.csv) used 82 bright reference stars and 40 separate validation stars measured in ten held-out scan groups. Among these stars, the clipped group-weighted RMS fell from 1,849 to 1,667 ppm. The lower 95% bootstrap bound on the fractional improvement was −3.5%. Although the host also showed reduced scatter, the bright comparison group failed the predefined criterion. We therefore keep the uncorrected result.

| Predicted event | Target deficit (ppm) | Median reference deficit (ppm) | Reference stars |
| --- | ---: | ---: | ---: |
| Near egress | +420 | −312 ± 139 | 17 |
| Near center | +307 | +420 ± 190 | 46 |

These [deficits](measurements/gaia_field_events.csv) use training medians. The depth fits also estimate a constant. The reference uncertainties use a scaled median absolute deviation and assume independent stars. At the central event all three magnitude groups were fainter on average. Near egress all three groups went the other way. This makes the changes in the neighbors less persuasive as independent eclipses. The two strongest nominal neighbor tails from cycle 15 become 0.138 and 0.100 under the field subtraction. It passed both validation checks only for TIC 164767177. There were only four bright comparison stars on the same CCD row at the first event.

**Sensitivity.** Subtracting the field median as a diagnostic gives 633 ± 830 ppm. A training-only fit for scan angle, its second harmonic and gate gives 956 ± 900 ppm, versus 780 ± 934 ppm on those same 60 uncorrected measurements. Two crossings lack scan angles. Neither variant resolves a 187 ppm dip. The reported errors are conditional on each fitted model and can miss correlated noise. Adding 187 ppm to the deficit before reference selection recovered the full numerical shift in every fit. That injection tests the procedure and does not create new observations.

**Replay and search.** Run [cycle16.sh](analysis/cycle16.sh) in the analysis directory with PyArrow 21.0.0. The field and astrometry downloads passed row-group checksums and a fresh replay. The [inventory](analysis/inventory.py) returned unchanged identifiers on 15 checks. Four Keck archive requests returned HTTP 503 on repeated attempts, so those checks are unavailable this run. Expanded [SIMBAD](https://simbad.harvard.edu/simbad/sim-id?Ident=HIP+8152), ESO, NASA, arXiv, Zenodo and DataCite searches returned the same b and c entries, 26 ESPRESSO, two FEROS and two UVES observations. Twelve additional VIRCAM frames were from the same October 2016 sequence already missed by the timing screen. The RAVE alias led to the next test.

**RAVE controls.** The RAVE DR6 spectrum is available. Compare velocities on the same 2007 field and fiber configuration with their Gaia cross-matches, excluding HIP 8152. Require normal primary classification, positive uncertainties below 3 km/s in both surveys, RAVE correlation above 10, |zero point correction| below 10 km/s and at least three Gaia measurements. Estimate the median offset and robust scatter before interpreting the target. Compare HIP 8152 with a matched-release baseline as well as newer Gaia RVS epochs. Estimate a sensitivity scale for a single velocity difference. Do not interpret it as an upper limit on the orbital amplitude.

Use the wavelength and absorption pattern to check relative alignment of the RAVE and Gaia spectra. Verify the actual frame empirically against the calcium triplet before interpreting any shifts. Fit the sharper Gaia template smoothed to the RAVE resolution, allowing for a low-order continuum, line contrast and unknown primary velocity. Test a second similar spectrum over both signs of displacement from 60 to 180 km/s. Quantify sensitivity with injected shifted copies, a search-wide noise control and split Gaia templates. A candidate would require consistent line changes, template agreement and a one-sided search-wide tail below 0.01. Nearby lines, weak secondaries and different stellar types can evade this test.

### Cycle 17 results · 14 December 2026

**One independent spectrum from 13 August 2007.** The [RAVE observation](https://www.rave-survey.org/spectra/20070813_0138m19_102/) matches HIP 8152 within 0.24″ at the reference epoch, with the same Gaia identifier and plate, field and fiber in four reductions. [DR4](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=III/272), [DR5 and RAVE-on](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=III/279) and [DR6](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=III/283) all identify observation 20070813_0138m19_102. Its DR6 velocity is **41.28 ± 1.61 km/s**. The DR6 cross-correlation statistic is 39.46, with S/N 53.73 and a normal-star classification. The published −0.81 km/s zero point correction is already included. The public APOGEE DR16 and DR17 VizieR subsets returned no matches within 30″.

**Timing.** The sequence ran from 17:58:09 to 19:03:57 UTC, with 2,620 seconds of exposure across a 3,948-second span. The DR5 MJD falls inside that span. At its midpoint, converted to BJD TDB at Siding Spring, the sequence was 64.54 hours before the closest predicted transit. The formal timing uncertainty is 27 minutes. The predicted d contribution of +0.20 **m/s** is minute next to the velocity uncertainty of 1,610 m/s. With only one RAVE epoch, an instrument offset absorbs any putative planet signal. No new velocity was added to the orbit fit.

**Velocity comparison.** [Steinmetz et al. (2020)](https://doi.org/10.3847/1538-3881/ab9ab9) discuss the calibration and non-Gaussian RAVE–Gaia differences. The catalog labels velocities heliocentric and the paper describes a barycentric correction. The Sun's projected barycentric speed was only 0.0085 km/s, negligible here. We retain the catalog values. Among 55 other stars meeting the stated cuts on this plate, the median RAVE minus Gaia DR2 offset was +0.41 km/s. The scaled median absolute deviation was 1.59 km/s and bootstrap uncertainty on the offset was 0.26 km/s. The target's [adjusted difference](measurements/rave_velocity.csv) is **−0.43 km/s with a comparison scale of 1.72 km/s**. We combined the bootstrap error in quadrature with the larger of the formal difference error and field scatter. Even a change of about 5 km/s could be marginal. A binary observed at similar velocities in the two surveys could evade this check. The median of 20 Gaia DR4 velocities is 41.93 km/s. Those visits overlap the Gaia DR2 era and do not constitute another independent sample.

**Secondary spectrum.** We retrieved the [RAVE flux and error arrays](https://doi.org/10.17876/rave/dr.6/fits/20070813_0138m19) and checked all three strong calcium lines against the standard air rest wavelengths. RAVE's FITS grid places these lines close to rest. Gaia's [RVS epoch spectra](analysis/epoch_spectra.tsv) are barycentric. We removed the median stellar velocity from Gaia, converted vacuum to dry-air wavelengths and smoothed the median template from resolving power 11,500 to 7,500. The fitted relative alignment of +1.89 km/s is a registration parameter only.

On 592 pixels, we fitted primary velocity, continuum and contrast and projected out small velocity and width errors. We searched both signs of separation from 60 to 180 km/s in 5 km/s steps. The [largest positive score](measurements/rave_lines.csv) was at the −60 km/s boundary. Its search-wide tail was 0.615 under 10,000 random sign changes of 8 Å residual blocks. Alternating halves of the Gaia templates also failed. Local artifacts, template mismatch and line blending can hide a second source.

| Secondary light fraction | Mean recovery with randomized residuals | Recovered after injecting before the primary fit |
| --- | ---: | ---: |
| 0.0187% | 0.16% | 0/10 |
| 3% | 12% | 0/10 |
| 5% | 41% | 0/10 |
| 10% | 93% | 7/10 |
| 20% | 100% | 10/10 |

[Recovery](measurements/rave_recovery.csv) required crossing the 99th percentile of the maximum null score and locating the injected velocity within 15 km/s. The first calculation uses the projected linear response and 2,000 noise draws per separation. The second refits the actual pixels at ten injected shifts. With the odd Gaia template the latter recovered 9/10 even at 20% light. The test disfavored a bright, widely separated spectral twin. It cannot exclude a faint eclipsing system, merged lines or a companion with a very different spectrum. At the predicted phase of this one observation the orbital velocity could be small.

**Replay.** Run [cycle17.sh](analysis/cycle17.sh) with PyArrow 21.0.0. A fresh anonymous download reproduced the results. The DR6 spectrum is provided by the [RAVE collaboration](https://www.rave-survey.org/cms/documentation/spectra/), with the cited catalog data from CDS/VizieR. The modern spectra and comparison data come from ESA Gaia and DPAC.

## Cycle 18 · Test velocity-dependent blends in the Gaia calcium lines

**Question.** A secondary spectrum unresolved in the one RAVE visit could move across the primary's lines over Gaia's 20 visits. Use the same fixed period and epoch, the published Gaia time convention, barycentric wavelengths and the primary's median velocity. Search relative velocity amplitudes of either sign from 20 to 150 km/s and systemic offsets within ±80 km/s. Include the attenuation caused by subtracting the mean spectrum. Use same-star templates and independent subsets of the calcium lines. Test against randomized observation phases, holding nearby visits together, and inject several light fractions before subtracting the primary. Require a search-wide tail below 0.01 and consistency across visits and lines to flag a secondary. Quantify phase coverage and blind regions. These Gaia spectra are independent of TESS but reuse the Gaia velocity observations. Also refresh searches for other precise spectra and independent time series.

### Cycle 18 results · 14 December 2026

**No moving secondary passed the threshold.** The [Gaia RVS test](analysis/gaia_tracks.py) used all 20 visits. The largest gap was 0.174 of an orbit. Following the [Gaia DR4 epoch spectrum definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html), we used barycentric wavelengths and transformed TCB to TDB. We checked the air wavelengths of the three calcium minima after correcting for the primary velocity. In a ±1.2 nm window around each line we fitted a continuum, slope, depth, small shift and broadening per visit. We subtracted the weighted time mean from both observations and moving templates. Weighting assumes separable epoch and pixel errors. The nominal scores do not account for all correlated noise.

We searched 476 circular orbits using relative velocity γ − K sin(2π(t − E)/P), 10 km/s steps in γ and K, and spectra interpolated at 2 km/s intervals. We rotated phases randomly in 18 groups separated by gaps over one day. Each of 4,000 trials repeated the entire search. This comparison assumes group phases are exchangeable under the null and preserves short visit spacings.

- The [largest score](measurements/gaia_tracks.csv) at **K = +30, γ = +40 km/s** was 3.64. The 99th percentile of the trial maxima was 4.21. The empirical upper tail was **0.058**, above the specified 0.01. The three line scores were 0.26, 4.36 and 1.58. The 8542 Å line dominates. Omitting one group at a time gave 2.60–3.93. Excluding the deblended exposure gave an upper tail of 0.059.
- The fitted light fraction at this selected peak was 5.76% with formal error 1.58%. Selection of the strongest trial biases the estimate upward. This is a testable prediction for other instruments.
- [Injection tests](measurements/gaia_track_recovery.csv) used the measured primary as the moving spectrum, preserving the noise and rebuilding the primary after mixing. We injected both signs of five amplitudes and five offsets for each fraction. Recovery required a score at least as high as the original 99th percentile and both velocities within 10 km/s. We recovered **0/50 at 1%**, 16/50 at 5%, 40/50 at 10% and 46/50 at 20%. At 10% we recovered only 3/10 at 20 km/s. These are fixed trials in one noise realization. Slow, dissimilar and faint companions remain hard to see.

**Independent observations.** A footprint search of [Las Cumbres Observatory](https://archive-api.lco.global/frames/?request_id=1715820&reduction_level=91&limit=100) found 76 calibrated i-band images of TIC164767175.02 on 13 January 2019. These correspond to the 152 raw and calibrated science records in the [earlier snapshot](measurements/lco_coverage.csv). We matched all calibrated frame IDs to the observing request and checked the FITS catalog in [frame 10717770](https://archive-api.lco.global/frames/10717770/). HIP 8152 lies 0.74″ from the brightest detection. Its peak is 11.5% of saturation, with a formal single-frame uncertainty of 1,082 ppm. **The sequence ends 20.12 hours before transit.** The [CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/search/) CFHT, SDSS and Gemini optical records also miss the nominal windows. The [coverage table](measurements/track_coverage.csv) groups duplicate archive rows by observation ID and start, with geocentric timing corrections. These records can include overlapping survey fields. [GALAH DR4](https://www.galah-survey.org/dr4/the_catalogues/) returned no target spectrum by Gaia ID or a roughly 90″ wide coordinate box in Data Central. The control query returned five rows. A DataCite search by Gaia and infrared aliases yielded no additional records.

**Replay.** [cycle18.sh](analysis/cycle18.sh) uses the same environment as cycle 17. Independent least-squares projections reproduced three scores, including the best one. Fresh archive queries reproduced the coverage and all compact results. The Gaia spectra share visits with cycle 8.

## Cycle 19 · Test the Gaia peak with high-resolution optical spectra

**Fixed prediction before fitting.** A similar-spectrum star contributing 5.76% of the optical continuum and moving at +40 − 30 sin(2π(t − E)/P) km/s relative to the primary should leave moving lines in Keck HIRES and VLT ESPRESSO, if it enters their apertures. Fix this prediction without tuning the phase, velocity or wavelength bands. Use the five blue HIRES orders from cycle 12 and the two optical ESPRESSO bands from cycle 4. Align to the primary, remove static structure and fit a moving copy of the star. Require a positive flux estimate with a one-sided tail below 0.01 in each instrument and consistent signs across wavelength subsets. Estimate uncertainty by resampling nights, check shifts at alternative phases and inject the predicted fraction, weaker signals and the opposite velocity sign. Use recovery to decide which scenarios the observations could distinguish. The same visits have been used for velocities and a wider ESPRESSO search. Treat this as a test of the Gaia alternative only.

### Cycle 19 results · 14 December 2026

**The particular bright companion suggested by the weak Gaia peak fails both optical checks.** We tested the exact [cycle 19 prediction](https://github.com/desenyon/PlanetFinder/commit/881354f). A moving star with HIP 8152's spectrum contributing 5.76% of the optical continuum in both apertures would have been conspicuous. This result does not distinguish a real planet from every blend or a transit artifact.

| Existing spectra | Visits | Nights | Fitted secondary light fraction in ppm | Night bootstrap 95% interval in ppm | One-sided tail |
| --- | ---: | ---: | ---: | ---: | ---: |
| VLT ESPRESSO | 26 | 23 | −43 ± 39 | −111 to +41 | 0.862 |
| Keck HIRES | 79 | 79 | +113 ± 144 | −165 to +399 | 0.214 |

**Interpretation.** The two estimates straddle zero. Negative coefficients are allowed for the test. The quoted errors describe the scatter in a fitted ratio of stellar spectra at one prescribed velocity curve. They are **not transit-depth precision**. Neither instrument met the 0.01 detection threshold. The [two wavelength subsets](measurements/optical_track.csv) agreed in sign within each instrument but differed across instruments. Leave-one-night estimates ranged from −60 to −29 ppm for ESPRESSO and +66 to +162 ppm for HIRES. Offsets of a quarter, half and three quarters of a cycle also failed the threshold.

**Method.** We checked the original hashes of 26 [ESO](https://archive.eso.org/) spectra and 169 [KOA](https://koa.ipac.caltech.edu/) spectral products. The [alignment](analysis/track_spectra.py) uses the logarithmic barycentric wavelength grid for ESPRESSO. The primary velocity range is under 0.05 km/s. Of 84 HIRES flux and error pairs, one provided the stellar reference and 79 others passed the alignment criteria in at least one order. Requiring all five simultaneously would leave just 20. We used each order with its own valid visits (79, 77, 65, 49 and 21, respectively). The primary fit allows a wavelength shift and stretch at each visit. The rare bad pixels in a usable region are filled from the reference, which can reduce sensitivity.

The [moving-template fit](analysis/track_test.py) projects out continuum curvature, primary depth, shift and width changes, then removes the stationary mean from the pixels and template. We summed dot products and template powers over bands or orders, using equal pixel weights. Each of 10,000 bootstrap samples resampled whole nights and recomputed the time mean, holding the spectral basis and alignment fixed. The tails use 10,000 random sign changes of whole-night contributions, assuming independent symmetric noise between nights. Neither estimate includes stellar-template mismatch or calibration systematics.

**Injections.** [Mixing synthetic spectra](measurements/optical_track_recovery.csv) into the real, normalized data at 5.76% yielded 6.13% for ESPRESSO and 6.15% for HIRES. Rebuilding the stellar template from the mixture biases these large estimates upward. Both recovered 0.1% at the specified significance. At 187 ppm of moving stellar light, both fitted coefficients changed by 187 ppm but only ESPRESSO passed the threshold in this realization. Injecting the opposite velocity sign gave negative estimates on the prescribed curve and a clear recovery on the reversed one. Injections enter after extraction and alignment. These tests do not imply completeness for a different orbit, cooler spectrum, rapid rotation, unequal aperture throughput or a source outside the slit or fiber. The 10 km/s spacing of the Gaia search is coarse relative to an optical line width.

**Replay.** Use [cycle19.sh](analysis/cycle19.sh) in the pinned environment. The replay used the original checksum-verified local files because current Keck archive inventory requests returned HTTP 503. [Independent checks](analysis/cycle19_verify.py) recover the signed Doppler shift of an isolated synthetic line and compare the bootstrap computation with directly duplicated visits. These exposures were already used for stellar velocities. They are independent of Gaia but add no new velocity dates.

## Cycle 20 · Look for a gravitational timing signature

**Question before timing measurements.** Does the fixed 5.839-day orbit perturb the transit times of the known planets in a measurable way? Search for independently recorded transit times and light curves of **b and c** in the literature, CHEOPS, ExoFOP and other public archives. The [CHEOPS coverage](measurements/cheops_epochs.csv) includes one visit each to b and c. Check times and duplicates before pooling any measurements. Also refresh the searches for direct observations of d.

Use a coplanar, edge-on circular starting model tied to the measured periods and epochs. Calculate transit times for b and c with and without d over the observed dates. Start with the reported stellar mass and use 0.803 m/s for d, with zero and the higher template amplitude as controls. Verify the integration at a tighter tolerance. Remove a separate linear ephemeris for each known planet in both models. Compare the predicted residuals with timing errors inferred from real cadence, coverage and correlated noise. Inject those same perturbations before the timing fits. Require consistent signs across independent instruments or planets and a calibrated tail below 0.01 for a lead. If the prediction is below sensitivity, quantify the limit and prioritize a different source of independent evidence. A null timing result at inadequate precision cannot rule out the candidate.

### Cycle 20 results · 14 December 2026

**The predicted timing shifts are too small to distinguish.** The [plan fixed before the fits](https://github.com/desenyon/PlanetFinder/commit/94daaed) prioritizes new independent observations. The [inventory](analysis/inventory.py) returned 15 unchanged identifier lists. Four Keck queries gave HTTP 503. [Hobson et al., Table B.3](https://arxiv.org/abs/2605.27002) supply the reference geometry. The [November note](https://doi.org/10.5281/zenodo.24422474) and [December follow-up](https://doi.org/10.5281/zenodo.24923376) already report a candidate at this period. The latter uses the same five TESS sectors and 94 HIRES visits. Its 6.6σ HARPS claim concerns TOI-1117, a different star with an established RV planet.

The [additional search](measurements/timing_search.csv) found no target aliases in [ExoClock](https://www.exoclock.space/database/planets) planet, ground, literature, ETD and space listings or in the [NASA Exoplanet Watch export](https://epw.ipac.caltech.edu/results/) dated 9 September 2025. Counts cover overlapping sets. The ETD page lacked WASP-12 b so the parser also checks CoRoT-5 b. The Gemini footprint contains the known speckle images. Two [PEST files](https://exofop.ipac.caltech.edu/tess/get_file.php?id=26006) share 200 timestamps, all outside the nominal windows. The [observer](https://exofop.ipac.caltech.edu/tess/get_file.php?id=26008) reports saturation. These coverage checks depend on public release, naming and indexing.

**Dynamics.** For an edge-on circular orbit and a 0.838 solar mass star, 0.803 and 1.13 m/s correspond to 2.01 and 2.83 Earth masses. The [REBOUND simulation](analysis/timing_orbits.py) starts at BTJD 1380. We calibrated initial periods and phases to the observed mean clocks across the full baseline without using the individual fluxes. We located each inferior conjunction and differenced the results against a massless d. Tightening the IAS15 accuracy parameter from 10⁻⁹ to 10⁻¹² changed the differences by less than 0.000007 seconds. Numerical agreement does not address unknown eccentricities, inclinations or stellar parameters.

| Planet | RMS perturbation across the full schedule | TESS events | Median TESS error | CHEOPS event error |
| --- | ---: | ---: | ---: | ---: |
| b | 7.47 s | 11 | 289 s | 265 s |
| c | 0.57 s | 6 | 305 s | 198 s |

**Timing.** [The fit](analysis/timing_light.py) used native TESS and CHEOPS times and exposure-integrated transit profiles with fixed quadratic limb darkening. We required baseline on both sides and sampling of both edges, removed other transit windows, allowed a local slope and depth, and fitted the first two roll harmonics for CHEOPS. The [19 event measurements](measurements/timing_events.csv) are linear timing estimates around the no-d solution. We used the larger of white errors and the scatter of timing contributions in staggered 20-minute blocks. We removed separate epoch and period errors for b and c.

The [expected combined signal-to-noise ratio](measurements/timing_power.csv) was **0.097** and 0.136 at the higher mass. Even assuming known baselines, fixed depths and independent nominal errors it reached just 0.118 and 0.166. The fitted scale of the nominal perturbation was 2.48 ± 10.36 where one is the prediction. The one-sided tail from 20,000 event sign flips was 0.338, conditional on symmetric independent event errors. Shorter durations yielded 15.25 ± 9.78 and a tail of 0.029, failing the predeclared 0.01 threshold. Injecting the predicted flux change before the fit increased the primary scale by 0.9996. This verifies response in one noise realization. It cannot establish a detection or exclude d.

**Replay.** In [analysis](analysis/) use the pinned requirements plus REBOUND 4.4.10 and batman-package 2.5.3. Run `sh cycle20.sh`. Its [preflight](analysis/followup_preflight.py) checks a known circular orbit, transit depth, identifiers, archive hashes and time axes. Pass `--offline` for cached files. A second download reproduced the results. A separate least-squares solution recovered the fitted scale and uncertainty. Run `python inventory.py` and `python timing_search.py` for additional listings. The latter reuses local snapshots when present.

## Cycle 21 · Which transit predictions have independent velocity support?

**One of 56 passed the planned screen.** TOI-669 (TIC 124573851) shows a predicted 9.529-day velocity signal. It also appears in PlanetFinder's earlier [round 2 matches](../results/round2/matches.csv). This is a replication of a previously reported candidate. The [fixed public list](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59) notes a weak RV match. [Fraser (2026)](https://doi.org/10.5281/zenodo.24605133) explicitly claims the planet from TESS and HIRES. The archive query lists only TOI-669 b as confirmed. PlanetFinder has no priority claim on c.

We applied the [predefined screen](https://github.com/desenyon/PlanetFinder/commit/94daaed) to all 86 [TESS-Keck Survey XX](https://doi.org/10.26093/cds/vizier.22720032) hosts. Each TOI mapped to one TIC and agreed on the sky within 5.44″. Of 9,204 rows, 204 lacked velocities and 107 repeated the same target, instrument, time, velocity and error. We retained 8,893 unique measurements. The [census](measurements/tks_hosts.csv) found 209 photometric peaks, 69 passing signal-quality filters, 67 surviving the catalog and alias veto, and 56 across 40 hosts with 20 or more nights. The [input code](analysis/survey_inputs.py) checks exact survey table contents. The NASA default planet table is live, so changes can affect which tests qualify.

The [screen](analysis/survey_test.py) fits the fixed negative sine with offsets by instrument, a common linear drift and both quadratures for published planetary periods. We estimate extra variance under the null per instrument using robust residual scatter. The test flips whole UTC dates in the partial-regression score, conditional on independent symmetric nightly noise and fixed weights. The empirical tail uses a plus-one correction and 100,000 draws per peak. The family adjustment multiplies that estimate by 56. The method does not remove correlations across nights. The [controls](measurements/tks_controls.csv) reuse published clocks and velocities. Of 92 listed signals 86 gave positive amplitudes and 58 had nominal tails below 0.01. The controls include weak signals. They test the implementation and sign convention.

| [Fixed photometric prediction](measurements/tks_screen.csv) | Velocities | K ± night-cluster error (m/s) | Leave one night out (m/s) | Raw tail | Adjusted |
| --- | ---: | ---: | ---: | ---: | ---: |
| HIP 8152, 5.839276 d | 94 | 1.015 ± 0.544 | 0.792–1.181 | 0.0300 | 1 |
| TOI-669, 9.529232 d | 62 | 2.711 ± 0.498 | 2.603–2.981 | 0/100,000 exceedances | 0.00056 |

For comparability, this screen used the public list's clock for HIP 8152. The original project ephemeris stays fixed for dedicated follow-up. Two controls on that star gave 2.76 and 2.34 m/s. TOI-669 b gave 4.18 m/s. The adjusted value for c is at the simulation floor. It is neither an exact probability nor an estimate of the probability of a false planet. Published work on these stars already considered these observations. The next tests address rotation, adjacent events and blends.

**Replay.** From [analysis](analysis/) run `sh cycle21.sh`. A fresh anonymous download reproduced all three tables. [Checks](analysis/cycle21_verify.py) cover exposure identity, injected velocity signs, the control sample and correction for the full test family.

## Cycle 22 · TOI-669 independent activity, transit and host tests

**Fixed test.** Use 9.52923222053 d, BTJD 1550.98744908 and 2.88914 h (the archived PlanetFinder duration). Adopt 3.945152 d and BTJD 1546.1419 for b. No optimization of c's period or phase in the primary analyses.

- Search independent ASAS-SN data for a dip and for rotation at 20–60 days. Test c's period and four times that period directly, check nearby field stars, include camera and field offsets and quantify sensitivity by injection. Use nightly errors, season or block controls and report precision even on a null result.
- Test all four TESS sectors in corrected and uncorrected flux. Mask b. Repeat excluding events within 0.4 days of b. Test alternating transits, secondary eclipses and spatial offsets using difference images, catalog neighbors and high-resolution contrasts. Require a positive dip away from b across sectors and compare positions with b. Keep unresolved scenarios explicit.
- Test the 62 HIRES velocities by observing season, allowing a free phase, stellar activity and a harmonic of b. Compare against a rotation interpretation and estimate the sensitivity to correlated noise. Check the agreement of an RV-only period and phase with the predicted transits. Seek new velocities, photometry and earlier reports under all aliases. These analyses must distinguish replication of the published case from genuinely new observations.

### Cycle 22 results · 14 December 2026

[Measurements, figure, sources and replay](TOI669.md). Seven isolated events give 484 ± 56 ppm corrected and 409 ± 68 ppm in aperture flux. In aggregate those events favor the target. The original localization fails its target recovery control for all ten events together. Epoch 151 has a stripe across two columns. Modeling it changes the leading source. Epoch 0 still favors another star. We retained both fits.

The velocity search peaks at 9.53188 days. The predicted orbit improves four of five withheld seasons, but May–June 2021 strains the white-noise model. Simulations with long-lived activity at the candidate period reduce the evidence. ASAS-SN offers 18 independent windows with 1,703 ppm depth error. Three FEROS spectra show large shifts also present in atmospheric bands. LCO and PEST miss the windows. A second download and replay reproduced 15 compact tables. This is evidence for an existing claim with unresolved alternatives.

## Cycle 23 · Test Keck alternatives using independent stars

**Before the test.** Keep the same photometric clocks and the 50-day season boundaries. Use all other HIRES stars in the survey with at least 20 nights, subtract offsets, drift and listed orbital terms, and use one value per comparison star per UTC night. Require at least three stars for a nightly median. Compare no correction, direct subtraction and fitting a scale factor on the same subset. Measure the response to an injected common shift and uncertainty from star resampling. Check b as a control. Test sensitivity to offsets between seasons. Report the number of usable nights in the weak season before interpreting it.

Use the available calcium index measurements with seasonal offsets to test the candidate period, three and four times that period, and b. Test both quadratures, correct for four periods and repeat with robust clipping. Keep velocity and activity analyses distinct. A null calcium test cannot exclude a Doppler signal caused by stellar activity. A common shift or clear activity signal that materially changes the amplitude would warrant a new noise model. These diagnostics reuse target visits.

### Cycle 23 results · 14 December 2026

[Keck comparisons](TOI669.md#did-the-spectrograph-move-other-stars-too) covered every target night. The measured common component is 0.14 ± 0.46 m/s from resampling stars. The 2.74 m/s candidate signal falls to 2.60 m/s after a full subtraction. Activity tests at four periods gave no significant modulation in the calcium index. The weak season persists, with a smaller discrepancy after correction. Both reductions reproduce all five summaries.

## Cycle 24 · Independent HARPS survey

**Before testing velocities.** Use the [Trifonov et al. (2020) HARPS RVBank](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/636/A74). The target list shows 118 positional matches within 6″ of ExoFOP, 75 with at least 20 observations. Match a single TIC per star within that radius and flag ambiguities. Repeat the cycle 21 transit-quality, alias and known-planet rules using ExoFOP and NASA. Require at least 20 nights with valid unflagged nightly-zero-point-corrected SERVAL velocities and positive uncertainties. Split instrument offsets at the 2015 fiber change, use the same night-sign procedure with 100,000 draws and keep every eligible test in the family. Compare known transiting planet controls. Require an adjusted tail below 0.01 and a positive fit after removing any one night to trigger new follow-up. Include both surveys in the cumulative trial count. Check timing extrapolation, aliases and earlier reports before considering a discovery. Separate reductions of the same exposure count once.

### Cycle 24 results · 14 December 2026

**No additional survivor in HARPS.** The [input checks](analysis/harps_survey.py) reconcile 212,562 velocity rows across 2,912 stars. VizieR caps the displayed three-digit target counts at 999. The full observation table supplies the true counts. We verified identical row contents including multiplicities on two downloads with different row order. After removing flags, missing or invalid measurements and all ambiguous duplicate timestamps, 201,699 rows remain in the full survey.

The [catalog join](measurements/harps_hosts.csv) finds 118 matches within 6″, including two ambiguous matches to the same TIC that we excluded from testing. The match uses supplied J2000 coordinates and can miss high proper motion stars. Of 310 peaks on matched hosts, 62 pass transit quality, 58 survive the known-period veto and six have sufficient matched nights. Neither HIP 8152 nor TOI-669 receives a new velocity series in this join.

[Six tests](measurements/harps_screen.csv) used SERVAL velocities with nightly corrections and separate offsets before and after BJD 2457160. Integer BJD groups exposures by observing night in Chile. The smallest raw tail is 0.08975 for HD 106315 at 0.57748 d. None qualifies. Across 62 planned velocity comparisons, TOI-669 retains the only passing result with a revised adjusted tail of 0.00062 at the simulation floor. That calculation covers these two surveys under their assumed noise model. It cannot account for prior searches of these data, other trial families or red noise.

**Control failure and sensitivity check.** The [12 controls](measurements/harps_controls.csv) give nine positive amplitudes and five tails under 0.01. HD 15337 has an unflagged +2,136 m/s value in a segment with a median of −44 m/s. HD 106315 also has a +318 m/s value. After seeing this we repeated every fit excluding points beyond eight times the larger of the quoted error and 1.4826 times the median absolute deviation around each instrument segment median, for segments with at least five points. All twelve control signs become positive and seven tails are below 0.01. The lowest exploratory candidate tail is 0.130. Control recovery is incomplete. A failure at the extrapolated phase cannot rule out a planet.

Run `sh cycle24.sh` in [analysis](analysis/) to reproduce the tables from [HARPS RVBank](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/636/A74) and the cycle 21 inputs. [Tests](analysis/cycle24_verify.py) check the host selection, both control runs and cumulative trial count.

## Cycle 25 · Keck spectral shapes

If available, match public MAKEE spectra for TOI-669 by exact exposure ID to the velocity table. Use the C2 slit as the primary sample. Test whether the **shape** of blue stellar lines after alignment to the star, or the H-alpha core relative to the local continuum, varies with the candidate orbit. Use season offsets, other confirmed b as a control and the same four calcium clocks. Report calibration, signal injection and availability. Keep a null result separate from an independent Doppler detection.

### Cycle 25 intermediate result and held-out test

An initial archive pass yielded 34 usable C2 line profiles after the template and quality cuts. The curvature proxy at 3P = 28.5877 days gave a raw two-quadrature tail of 0.00274 and a 16-test adjusted tail of 0.04384. Its coefficients were −0.022854 on the negative sine and −0.012301 on the cosine, each evaluated about the candidate transit epoch. This is a possible rotation diagnostic. It could arise in the instrument. The curvature proxy is the coefficient of the template's second derivative per pixel, divided by the fitted scale.

**Before evaluating delayed files**, use the C2 exposures with KOA dates 20200606 through 20201031 inclusive and 20210620 onward, which failed on the first pass. Use the same reference and masks. Remove separate season offsets per subset. Test the fixed waveform above at 3P in that subset, require a positive coefficient with a one-sided night-sign tail below 0.01 for replication. Also report the fit on all usable data and the sensitivity of the velocity amplitude to including the shape indicators. The delayed set is a test of this line-shape pattern only. It cannot provide independent velocities.

### Cycle 25 results · 14 December 2026

After archive retries we recovered all 120 C2 products. The [held-out 22 profiles](TOI669.md#do-line-shapes-follow-the-orbit) reverse the apparent 28.59-day pattern in the first 34. The smallest adjusted full-data tail is 0.187. With three line-shape terms, c moves from 2.95 to 2.99 m/s on matched nights. This tests a specific explanation of the velocity signal. The 9.529-day asymmetry precision and nine usable H-alpha cores are insufficient to exclude other activity. The seven summary tables reproduced from the verified spectra.

## Cycle 26 · Gaia observations before TESS

While the Keck retry runs, a check of the Gaia DR4 public Parquet files in region 620 found 60 G-band rows and 27 velocities. Inspection revealed two fainter-than-median G measurements in **one** nominal c transit, and resolved field-star measurements. This follow-up is exploratory. Include all nine TIC positions used by the TESS image analysis. Match CCD and transit tables by transit ID, remove duplicate crossings and convert from TCB to TDB. Compare the two observed G fluxes with the fixed template, the known b control, matched out-of-transit pairs, and per-detector measurements of the same event. Account for the single-event limit. Check depth sensitivity in both colors and velocities separately.

For each resolved star, test a constant fractional eclipse large enough to account for the aperture depth, under both the maximum measured aperture throughput and full flux admission. Report overlap and sensitivity to timing and color, particularly for TIC 124573850. Do not apply limits from resolved stars to unresolved companions. Report the Gaia velocity precision independently.

### Cycle 26 results · 14 December 2026

[Gaia resolved the eight neighbors](TOI669.md#what-gaia-saw-before-tess) during a single predicted transit. All eight are disfavored as the source of a recurring same-color eclipse with the measured TESS profile. TIC 124573850, the sector 9 alternative, has only one crossing. Its sensitivity limit with ±15 minutes of timing shift corresponds to 77 ppm in the TESS aperture model. The target G depth of 944 ppm has a 734–992 ppm noise scale. The 27 Gaia velocities give a 274 m/s amplitude error. A second download and replay of the three Gaia summary tables passed.

## Cycle 27 · Subarcsecond Gaia images

Use the region 620 Gaia DR4 Golden Sample epoch images and astrometric geometry for TOI-669. If Class 0 scans are available, apply the existing HIP 8152 split-sample image procedure to the same six radii (150–525 milliarcsec) and 24 angles. Require the weaker of two disjoint stacks to exceed the 99th percentile of the null maximum over all 144 positions. Use 1,999 randomized orientations of observing groups. Inject companions at 409, 484, 1,000, 3,000 and 10,000 ppm. Count a recovery only above threshold within 100 milliarcsec of the injected position. Report the fraction recovered at each separation. These are tests of a static source in Gaia G, subject to the assumed profile, calibration and projection of a real companion into the empirical stellar template.

### Cycle 27 results · 14 December 2026

[High-resolution images and injection tests](TOI669.md#how-faint-a-close-companion-could-gaia-detect) gave no peak above the two-stack cutoff. Of 144 positions, three injections at 484 ppm and 93 at 3,000 ppm were recovered. Gaia is much more sensitive to a 1% source at 225–525 milliarcsec, recovering all 120 such injections. A second download reproduced the three tables and the original HIP 8152 checks still pass.

## Cycle 28 · Test whether b and the candidate can orbit the same star

First check for fresh HIP 8152 or TOI-669 data. For TOI-669 use the fixed clocks, isolated primary events and a physical transit profile integrated over the exposures. Estimate the stellar density implied separately by b and c under circular orbits without using the spectroscopic density in either fit. Compare with the expectation from the external stellar mass and radius and with a common-star fit. Include limb darkening, impact parameter, dilution and time-correlated residuals in the uncertainty checks. Use both aperture and corrected light curves, and simulate blends to measure which cases the shape distinguishes. A density discrepancy could also arise from eccentricity. Agreement alone does not identify the source. Quantify alternative hosts that survive the resolved Gaia and Gemini tests before assigning a validation probability.

### Cycle 28 analysis choices

Keep the 18 b and seven c isolated windows from cycle 22. Use the fixed clocks, two-minute exposure integration, event-specific intercept and trend, and nonnegative correlated noise estimated away from both transits. Use quadratic limb darkening over the physical triangular parametrization. Sample the circular stellar density independently for each signal with a log-uniform prior from 0.08 to 6 solar densities, radius ratio log-uniform over 0.005–0.15, and uniform impact parameter conditional on transit. Compare against an external 0.90 ± 0.05 solar masses and 0.99 ± 0.04 solar radii after fitting. Include alternative dilution and aperture flux. Compare a shared density fit with separate fits. A substantial penalty for a common density, or inconsistent changes between reductions, would challenge the simplest circular on-target model. Measure the sensitivity of the shape test to larger occultors with simulated signals. Do not treat a sampled posterior density or agreement with b as a false-positive probability.

### Cycle 28 result · 14 December 2026

The [joint density fit](TOI669.md#can-both-transits-come-from-the-same-star) costs Δχ² = 0.52 for a common density, or 2.66 at the external estimate. All 2,048 large diluted eclipse injections have a small-occultor match within three noise standard deviations. Shape alone cannot isolate the host. A clean replay reproduced all four tables.

All 19 HIP 8152 inventory digests matched. For TOI-669 we recovered the same four TESS sectors and 65 HIRES archive entries. ESO lists three FEROS spectra and VHS imaging. The NEID, KPF and ESA CHEOPS checks produced no new observations. NASA listed only b. DataCite, Zenodo and the ExoFOP inventory led back to the prior claim and existing follow-up. OpenAlex rate-limited requests and the MAST CAOM cone searches timed out. Those searches are incomplete. A name search on the LCO archive recovered NRES spectra absent from the footprint search.

## Cycle 29 · Spectroscopy and infrared imaging outside the original two-instrument case

The ExoFOP file inventory yielded six CHIRON spectra on two nights, one TRES exposure and three Keck NIRC2 images and contrast curves. The listed NRES nights and available infrared light curves also merit a coverage check. For CHIRON compare the two epochs after accounting for b, using the predicted 2.711 m/s sine for c. Verify order wavelengths, reference frame, instrumental repeatability, wavelength dependence and response to injected shifts. Treat each night as one independent epoch. Check whether a single constant velocity offset suffices and whether precision actually distinguishes the two predictions. A single TRES exposure cannot add an orbital semi-amplitude. For photometry use the fixed transit predictions and check overlap and depth errors. For Keck compare the three contrast curves with the eclipsing flux needed under alternative companion colors and eclipse fractions. Verify the image identity, scale and central profile. Distinguish delivered products from direct measurements of detector saturation.

### Cycle 29 spectroscopy controls

A coarse comparison to FEROS located the lines at the expected topocentric offsets for CHIRON and TRES. The South African NRES spectra instead have a further offset near 83 km/s, consistent with vacuum wavelengths. Some telescope pointings disagree with the target position. Before measuring relative shifts, require order-by-order agreement after correcting the wavelength convention and observer motion. Do not use the discordant pipeline velocities. Keep one zero point per instrument and site. Use 4,700–5,700 Å, split at 5,200 Å, and compare with a red 5,700–6,500 Å diagnostic. Check injected shifts, scatter between subexposures and order differences. Test the fixed b and b+c predictions within each site only. A precision estimate that omits night-to-night drift is optimistic.

### Cycle 29 results · 14 December 2026

[CHIRON and NRES](TOI669.md#what-did-the-other-spectrographs-see) distinguish b from b+c at only 0.075σ and 0.015σ in the optimistic noise model. The [infrared test](TOI669.md#independent-infrared-observations) sampled two separate events with errors at least 24 times the TESS depth. Three Keck contrast curves constrain redder blends. The raw archive search also found 31 NIRC2 frames for TOI-669. The corresponding HIP 8152 NIRC2 search was empty. The 57 and 73 nearby OSIRIS records respectively are all labeled calibration. Neither NIRSPEC nor NIRES had entries in the two search boxes. The NASA stellar table gives a mass uncertainty of 0.06 solar masses in the Akana Murphy row, correcting the 0.05 planning estimate. The fixed-density fit uses only the central values.

## Cycle 30 · Recheck the Keck detector data and sensitivity to blends

Use the [31 archive IDs](analysis/nirc2.tsv) and the detector headers. Check saturation and conservative nonlinearity separately. Select the nine nominal short exposures in each of K continuum, Brγ and J continuum with no saturated pixels. Inspect the four longer exposures as exclusions. Register using the primary. Form separate stacks per band. Search for sources recurring at the same location in K and Brγ on different nights. Use the weaker standardized score and rotate one map relative to the other to estimate the largest chance alignment. Check J separately. Inject equal-color point sources spanning the minimum flux for 409 and 484 ppm, a 50% eclipse and brighter sources. Track recovery across position angle and distance. Prefer robust detections with a resolved position and agreement across bands. Report limited sensitivity and shared optical artifacts. No direct validation probability follows from these images.

### Cycle 30 results · 14 December 2026

[Keck detector inspection](TOI669.md#did-the-two-keck-nights-resolve-a-companion) found 27 frames with zero archive saturation counts. Four longer frames failed. The strongest common feature is below the rotation threshold and has a partial analogue around another star. At 0.50″ we recovered 24/24 injected 3,000 ppm sources and 0/24 at 484 ppm. At 0.10″ even 1% sources failed this conservative two-night criterion. A second retrieval of all 85 frames reproduced the four summaries.

## Cycle 31 · Does the Keck feature recur at its predicted position in Gaia?

Use the fixed peak of cycle 30 and the FITS linear sky transformation. Test the comoving hypothesis and a distant stationary background source, propagating TOI-669 proper motion and annual parallax from the Keck epoch to each Gaia crossing. Do not recenter on the largest Gaia residual. Require consistent evidence in both disjoint Gaia sets. Assess orientation permutations, positional uncertainty, recovery of a 0.6% equal-color source and the faint end needed for a total eclipse. The Keck response is only a flux proxy. An orbital companion can move, a background object can have its own motion and color differences matter. These follow-up tests reuse the cycle 27 images. Refresh time-series searches before deciding whether either candidate can advance.

### Cycle 31 results · 14 December 2026

[The predicted-position test](TOI669.md#does-gaia-see-the-keck-feature) disfavors a 6,000 ppm equal-color source on the two simple trajectories. Both halves are below threshold for the actual images. We recover none of the simulated 484 ppm signals at the central position or its eight offsets. The [archive checks](TOI669.md#further-independent-checks) also found two early velocity epochs, no SPHEREx coverage of c and no new precision photometry. The HIP 8152 list of SPHEREx detector identifiers is unchanged. These results leave both candidates open. The [integrated runner](analysis/survey_replay.sh) passed cycles 28–31 with the pinned package versions and reproduced the companion recovery chart byte for byte.

## Cycle 32 · Can a moving contaminant produce the apparent Keck signal?

Check fresh HIP 8152 and TOI-669 data and literature first. Give priority to a genuinely independent orbit measurement. If none emerges, test diluted spectroscopic binaries against the fixed 9.52923222053-day prediction. Use the original Keck spectral orders free of iodine and a template made without the tested night. Search for a second spectrum moving with either sign of the orbital velocity. Include the double-period case, different systemic velocities and a range of spectral types. Calibrate the largest search response with night permutations and measure recovery by injecting shifted stellar light into the actual spectra. Check whether surviving contaminants can produce both a 484 ppm eclipse and an apparent 2.71 m/s signal without conflicting with the resolved images or line shapes. Independently test any predicted second spectrum in the TRES, CHIRON or other public spectra at their actual phases. A non-detection where sensitivity is poor leaves that alternative open. Reusing the Keck visits adds no orbit measurements.

### Cycle 32 analysis choices before measuring orbital coherence

The 19 HIP 8152 inventory entries still match by observation ID. TOI-669 has the same TESS sectors, 65 HIRES files, ESO records and ExoFOP file list. No new instrument series emerged in the KPF, NEID or ESA CHEOPS queries. Zenodo, DataCite and SIMBAD returned the same identifiers. The direct DACE endpoint returned HTTP 404. For TOI-669, the original 60 C2 nights pass the archived file checks. Preliminary wavelength comparisons with FEROS identify eight usable blue order regions between 4,380 and 4,845 Å. Some orders are unusable on some nights. The wavelength registration is determined without the transit phase.

- Use the eight order centers near 4404, 4459, 4516, 4574, 4633, 4694, 4757 and 4821 Å, with independent quality checks. Use the common stellar rest frame and subtract the other nights' mean spectrum for each order. Project out stationary line shape, shift and low-order continuum terms. Count each retained night once.
- Test copies of τ Ceti, HD 192310, HD 85512 and GJ 887. Use circular velocities around the primary with relative systemic offsets from −50 to +50 km/s every 2.5 km/s. Test both velocity signs for semi-amplitudes 5 through 90 km/s every 5 km/s at the fixed period and twice the period, fixing conjunction to the observed epoch. Rank positive responses after normalizing by the spread under within-season phase reassignment. Calibrate the entire maximum with 999 synchronized permutations of nights within the five observing seasons. Require a search-wide rank fraction at or below 0.01 before interpreting any peak as a detection. Check independent spectra even for the largest marginal feature.
- Inject other spectral templates into the aligned spectra at known shifts. Keep the original masks, noise calibration and ephemeris. Test recovery for minimum eclipse light and brighter cases. Check the effect on the apparent Doppler signal with a linear shift approximation in the iodine wavelength region. A response in this approximation does not guarantee the same bias in the published velocity pipeline. Test color and orbital assumptions explicitly. The sensitivity claims will apply only to the tested configurations.

### Cycle 32 follow-up choices after the first scan

The largest Keck response is at +65 km/s, offset +47.5 km/s, with the HD 85512 template at the original period. Its whole-grid permutation fraction is 0.352. Freeze that location for TRES and CHIRON. Initial single-lined blend simulations give 374 of 11,808 optical bias curves within nine χ² units of the fixed sinusoid when allowed to contribute 484–30,000 ppm near 800 nm. None is at twice the period. This tolerance is a sensitivity screen. It is unrelated to a posterior probability.

Test the 39 positive-sign cases, where the tracked light source can be eclipsed at the observed epoch, over the entire allowed light interval. Include the 335 reverse-sign cases in the spectroscopic check but keep them distinct. A reverse sign requires a disappearing second light source to make the observed eclipse, outside the dark-occultor approximation. Inject each surviving track into the aligned Keck spectra, estimate the shift of its expected score, and compare with the actual score and the one-percent lower tail from the same permutations. Evaluate the Keck K contrast at multiple separations.

For the positive sign, use a circular dark-occultor model and the actual seven TESS windows. Try representative primary masses and radii for each template, check variation in stellar parameters and allow an oversized occultor. Compare against the cycle 28 small-object reference using the same covariance and integration. Fit dilution over the interval supported by the velocity approximation. Track loss of fit, primary and secondary sizes and dependence on the assumed stellar population. Do not reject eccentric systems, luminous secondaries or off-grid blends using this conditional experiment.

### Independent prediction and red-order control

The initial velocity and blue-line tests leave 26 positive-sign cases at some brightness. Of these, the best simultaneous fit in the expanded size ranges uses the GJ 581 proxy, a +5 km/s semi-amplitude and zero systemic difference. It contributes 3,993 ppm near 800 nm. The next-best uses +2.5 km/s offset and 4,494 ppm. The best expanded fits use an unusually large radius at a low primary mass and no limb darkening. Retain that sensitivity to the assumptions.

Before inspecting the independent comparisons, test these two predictions and the +65 km/s, +47.5 km/s HD 85512 peak. Compare CHIRON, TRES and the registered South African NRES exposures against FEROS and the indicated stellar templates. Use 4,700–6,200 Å with orders containing the HARPS detector gap omitted. Measure empirical shifts of the template to test the response, retain the independent instrument uncertainties, and flag sensitivity to shared primary residuals. A single exposure can test a second set of lines at a predicted velocity but cannot measure the orbit. As an additional diagnostic use the iodine-free Keck red orders near 6,730 Å for the two close M-star models. Account for the actual wavelengths, barycentric offsets, varying profile and rotation of the hypothesized secondary. Treat these Keck diagnostics as shared visits.

### Red-order sensitivity extensions

The two leading GJ 581 models predict much stronger correlations than observed in the seven-pixel extraction. Test the sensitivity of this result with five- and nine-pixel extractions and compare GJ 887 and GJ 699 spectra on the same tracks. Try projected rotation of 2, 5, 10 and 20 km/s. For each injected light fraction, measure the response with both a matched pattern and the original 2 km/s GJ 581 filter. Also test the minimum light required for all 39 models surviving the blue and velocity screens at 2 km/s. Use three estimated errors as a diagnostic tolerance. The red and blue fits reuse Keck visits, and rotation and color changes would also alter the velocity fit. Do not multiply the diagnostics into a validation probability.

### Rotation and velocity

At 10–20 km/s projected rotation the red test weakens. On each of the two fixed tracks and for all three cool templates, convolve the optical template with the same rotation kernel used on the red CCD. Refit the velocity over 484–30,000 ppm and intersect the interval within nine χ² units with the upper light estimate plus three errors from the seven-pixel matched test. Inspect the losses at the original brightness as well as the overlap at any brightness. Check any overlap by re-injecting at its lower boundary. Use the original assumptions about an unresolved spectrum and approximate stellar colors. This is a follow-up diagnostic, with no new probabilistic interpretation.

### Testing the remaining rotation cases

Five of the 24 broadened cases pass both brightness intervals. All use the GJ 887 spectrum. Apply the same blue-line lower-tail test to these tracks with the broadened injections. Try representative mass 0.49 and radius 0.47 in solar units with the same nominal and expanded ranges. Optimize a single light fraction with the eclipse and velocity models as above. Where the brightness intervals do not overlap, keep the red-compatible fit as a diagnostic, flagged as failing the blue check. Compare to the Keck contrast measurements. This sensitivity extension is conditional on a restricted range of stellar sizes and spectra.

### Cycle 32 results · 14 December 2026

[The independent spectra](TOI669.md#test-the-predictions-on-other-instruments) neither establish the moving lines nor have the sensitivity to reject the two cool-star models. The standard Keck products for the chosen red order failed registration. We acquired 60 original detector images and recovered that order on all 60 nights. The slow GJ 581 models predicted 3,993 and 4,494 ppm. We measured −89 ± 325 and −565 ± 332 ppm. The conclusion holds across the specified aperture and wavelength tests for slow rotation. The injections start after spatial extraction and assume a blended source entering the slit with the target.

[The rotation extension](TOI669.md#how-much-does-stellar-rotation-matter) yields four expanded cases with acceptable diagnostic losses. At offsets 0 and +2.5 km/s they use 3,903 and 4,140 ppm for 10 km/s projected rotation, and 17,153 and 16,629 ppm for 20 km/s. Their minima all sit on the adopted upper brightness boundary. The approximate K contrast cuts into the allowed range at 0.2″. The spectra alone have not eliminated these examples. No independent planetary confirmation follows.

### Further wavelength prediction

Test the remaining GJ 887 examples against the unexamined red regions near 6,605, 7,430 and 7,753 Å. These are within the FEROS and GJ 887 wavelength ranges, outside the main oxygen bands and separate from the 6,729 Å order used to select them. Use the 57 nights with their own original wavelength solutions where possible. Require the same registration checks, compare common nights, and propagate shared night and season noise across regions. Test the same +5 km/s orbit and both offsets, using the faintest light compatible with the velocities as well as the selected eclipse brightness. Use the same three-error diagnostic, test recovery before interpreting non-detections, inspect the individual orders and check for sensitivity to telluric residuals. These are held-out wavelengths of existing visits. Recheck new visits and literature before expanding to another system.

### Other red regions

Per-order wavelength solutions and quality cuts leave 56 common nights. The region at 6,729 Å needed three fallback guesses. Other orders have different usable sets. The three new regions jointly recover 0.991–0.998 of the injected response. The predicted eclipse brightness differs from the measured light by 1.15–2.44 error scales with standard processing. Removing high-scatter wavelength columns gives 1.42–2.53. None reaches the three-error threshold. See [the reserved regions](TOI669.md#three-more-wavelength-regions) for details.

## Cycle 33 · Separate Gaia spectra of TOI-669

A previous local listing for Gaia RVS spectra contained an HTML file browser, so the lack of entries in that index does not establish absence of spectra. The previously published Gaia pipeline velocities and photometric tests used different, verified files. Check the archive's XML object listing and source ID coverage for region 620 in the RVS and XP epoch products and XP crowding flags. Check the file count, schema and source identifiers. If the spectra are present, test the 9.52923222053-day fixed orbit and the known b as a control. Use the actual Gaia time scale. Test small shifts by injection, and check whether the spectra can reveal a second, moving spectrum at the predicted amplitudes. For XP spectra, inspect crowding at the predicted transits and test color changes where the calibration allows. Compare against the noise in other visits before making any astrophysical inference. Keep separate the Keck and Gaia observations, and count the different Gaia reductions only once.

### Gaia input and test choices

The direct ESA XML listing has 46 RVS, 27 XP and one XP crowding file in region 620. The source ID gives 27 velocity spectra, 60 XP records and 59 crowding records. They match previous Gaia crossings. Compare the RVS line shifts with the other visits' mean after removing continuum and depth. Use smooth and cubic derivatives and calibrate both orbit responses with symmetric injections at each clock. Fit a free offset, drift and b, and inspect dependence on the single RVS visit with deblended CCDs. Predict the 65 km/s peak and the four rotating alternatives on the calcium triplet. Use a separate ESO FEROS spectrum of HD 217987 (GJ 887) where ESPRESSO does not cover the triplet. Only use stars whose spectra can be registered on the expected lines. Check the faintest allowed brightness by injection and use empirical errors.

Both XP visits of c are in one event. Test integrated flux with matched gates, separate estimates using the flags in the release, and the BP/RP ratio where the same gate pair has usable out-of-event points. The first measurement has the prefilter exclusion flag. Carry it only as a diagnostic. Two possible contaminants are listed for both spectra in both bands. The all-source table flags both as potential artifacts along the bright star's diffraction spikes. Test their nominal positions against the Keck images for co-moving and background hypotheses, respecting the very large position errors. Treat any nominal magnitudes as conditional on real sources.

The FEROS spectra show a gap at the blue wing of the 8542 Å line in both comparison stars. Use only 8498 and 8662 Å for secondary spectra. Check the line centers against their expected wavelengths before folding. Report both fixed-template recovery and sensitivity, using simple per-visit continuum, depth and shift projection. Compare an optimistic precision with no per-visit line-shift nuisance terms as well.

### Cycle 33 results · 14 December 2026

[Gaia epoch spectroscopy](TOI669.md#do-gaias-individual-spectra-settle-the-orbit) provides 27 RVS spectra on the same visits as the catalog velocities. The fitted uncertainties of 274–275 m/s swamp the predicted 2.711 m/s. The outer two calcium lines also lack sensitivity to all five predictions. Two XP crossings of one candidate transit leave just one sample after the quality cuts. Even the better of the two flux error scales exceeds 12,000 ppm. Both possible blending entries have spike flags. None of their nominal positions in Keck shows convincing light for either assumed motion. These checks narrow the interpretation of the Gaia observations but leave the orbit unresolved.

Replay with `sh survey_replay.sh spectra`. A second extraction from the ESA object files checked the group hashes and reproduced the results. The comparison spectrum transfer changed an ESO processing-time comment. We verified that the two copies differed only there, normalized the delivery comment for hashing, and repeated the download. The [manifest](analysis/gaia669_comparison.tsv) contains the normalized hashes.

## Cycle 34 · Legacy Doppler surveys

Neither lead acquired new Gaia visits. The California Legacy Survey and Tal-Or corrected Keck velocities are accessible through CDS. The position-only survey check suggests possible unlisted clocks on HD 189733, HD 209458, HD 50554 and HD 97658. Before measuring their velocities, use all unambiguous ExoFOP matches within 6″, the same transit and alias cuts as cycle 24, and at least 20 distinct observing nights. Use the published coordinates from Tal-Or for the corrected HIRES series. Check both lists for HIP 8152 and TOI-669. Keep the fuller California Legacy Survey series as primary when eligible. Compare the corrected Keck fit separately wherever available. Count each transit prediction once, and never combine repeated measurements as independent evidence.

For the primary test fit the transit-predicted circular sine, separate instrumental offsets, drift and both quadratures of known orbits. Group by UTC observing date as in the TESS-Keck test. Use the existing 100,000 night sign reversals, positive leave-one-night estimates and family-adjusted tail below 0.01 across all 62 earlier tests and every new primary test. Include known transiting planets as positive controls. Flag sensitivity to in-transit spectra of known planets by repeating without those visits. Assess phase drift from the long extrapolation before interpreting a null result. Run additional checks for any survivor without using a second reduction of existing Keck points for confirmation.

### Cycle 34 follow-up · HD 189733

Four new unique predictions meet the survey cuts. One passes the initial screen, the 2.9070463727 day signal on TIC 256364928. Its fitted Keck amplitude is 19.95 ± 1.78 m/s. However 71 of 123 exposures are on one night around a known transit. Excluding the published primary transit intervals with a half-hour buffer reduces the estimate to 8.98 ± 2.48 m/s, raw tail 0.00261. The corrected HIRES reduction has 94 timestamps within two minutes of the California series. It does not independently establish the orbit.

Freeze the search center at BTJD 2420.0621437, width 3.010907 hours, depth 103 ppm. Check all three two-minute TESS sectors with quality zero, and seek sector 14 data outside this discovery series. Require usable coverage on both sides of each event. Mask known HD 189733 b primary and secondary conjunctions by ±1.6 h using the Agol clock, with a less restrictive primary-only diagnostic. Compare local quadratic and linear fits in ±8 h windows, raw and corrected flux, a recovery test adding 103 ppm before fitting, event scatter, phase controls and consistency among sectors. Report all usable events and inspect individual leverage. Check whether the radius inferred for an on-target circular event, duration and candidate velocity mass could describe the same body. The known planet provides a timing and velocity control. Check night-balanced velocities and exclude the entire 71-exposure night. Use genuinely separate instruments or epochs to test any surviving prediction.

### Independent predictions before fitting CHEOPS and SOPHIE

The local TESS fit gives 97 ± 40 ppm across 21 usable events, mostly from sector 81. The sector 14 cutout lies entirely in detector columns 21–43, off the active pixels. ESASky lists 17 separate CHEOPS series. Three of them overlap a predicted eclipse and avoid primary transits of b. A fourth overlaps both. Freeze the same candidate epoch, period, duration and 103 ppm depth. Use the first three as the main test. Report the fourth with the primary of b masked. Use per-visit baseline, slope, background, two harmonics of roll and an occultation template at the predicted secondary of b. Test alternate roll and time models. Use good-quality samples only. Compare against injections and the same relative event locations on the other visits, group errors by spacecraft orbit and by event, and report the effect of omitting visits. A fit based entirely on one epoch cannot confirm the planet.

Boisse et al. (2009) give 33 independent SOPHIE measurements. Fit the predicted orbit with a free offset, velocity drift and both quadratures of b. Check night counts and sensitivity to jitter. Check the newer Teklu Keck releases for distinct nights using velocity times, fit original and new Keck epochs separately where possible, and count repeated exposures once. Derive the physical mass and radius implied by the common-host circular model as a plausibility check.

### Survey weighting and the HD 189733 alternative

The three uncontaminated-by-primary CHEOPS visits yield 8 ± 56 ppm. SOPHIE gives −3.65 ± 2.91 m/s, recovering the hot Jupiter at about 201 m/s. The strong Keck candidate fit survives dropping the densely sampled night alone. However three pre-upgrade Keck observations were too few to estimate an instrument-specific excess variance. They received their nominal errors while the substantial excess noise was included for the later era. The later era by itself after dropping the dense night gives 3.62 ± 3.18 m/s. This shows why one-at-a-time removal need not expose several high-weight points.

Recheck the same 66 primary clocks with total squared fit weight one per observing night, distributed equally across the night's exposures. Retain the exact original velocity timestamps, nuisance terms, nightly sign test, multiple-testing correction and leave-one-night criterion. This second weighting is a robustness check after seeing the original screen. Count neither a new test statistic nor a second reduction as independent evidence. In the HD 189733 diagnostic separately vary use of the sparse detector era and the unusually dense night.

### The other night-weighted lead

The night-balanced screen still selects TOI-669 and no longer selects HD 189733. It also flags TIC 408618999, TOI-1736, at 1.01038699279 days and BTJD 1790.85072267. This is a sensitivity check selected after the original screen. The catalog includes a known 571.25-day giant planet with a large eccentricity. A circular control leaves its harmonics unmodeled.

Before inspecting separate SOPHIE measurements, predict the same negative sine as in the two US instruments. Compare candidate fits with circular controls and with the actual eccentric velocity curve of c. Use the TESS-Keck values of eccentricity 0.3685 and argument 2.8312 radians. Test the interpretation of time 1701.81 as conjunction and as periastron against the observed giant. Keep the giant shape giving the correct velocity and test local changes in eccentricity, period, angle and time as nuisance terms. Fit offsets, drift and both quadratures of b. Test both velocity weightings on TKS and the separate SOPHIE series and check recovery of the known planet b. A candidate that disappears after the giant is modeled or fails the fresh SOPHIE prediction cannot be confirmed by the preliminary velocity match.

### Cycle 34 results · 14 December 2026

[Four more transit predictions](LEGACY.md) have precision velocity coverage in legacy surveys. The 19.95 m/s Keck match at HD 189733 is implausible for a 103 ppm undiluted transit. The sparse detector era, dense transit night and known planet make the result sensitive to weighting. Independent CHEOPS gives 8 ± 56 ppm and SOPHIE gives −3.65 ± 2.91 m/s. A smaller signal below these uncertainties remains possible. The second weighting test also exposed an apparent 15 m/s signal at TOI-1736. Modeling the 571-day eccentric giant removes the velocity evidence. Separate SOPHIE observations give −0.53 ± 0.60 m/s and recover b. Keep both cases out of the confirmation queue.

TOI-669 retains support across both weightings. The 19-source HIP 8152 and further TOI-669 inventory checks yielded no new orbit measurements in this run. The legacy archive match also adds none. Replaying stages 21 and 24 verified that their original outputs are unchanged. A fresh stage 34 replay verified the new tables.

## Cycle 35 · Independent photometry across the survey

An ESASky query returns 2,938 CHEOPS observations. Match the entire inventory to HIP 8152, TOI-669 and all 66 tested predictions before ranking by data quality. Verify target positions, repeated observation IDs and actual exposure windows, then keep only usable, independent events. Use the original phases and durations. Exclude the known transits and secondary windows, assess the roll and background response by injection and require separate epochs with time on both sides where possible. Keep the already tested HD 189733 visits separate. Compare against shifted predictions and controls. Report the tested family size, the achieved depth precision and which candidate actually has the strongest independent evidence. Do not count overlapping products twice. If none can test the original dips, expand the match to the full list of independently selected TESS clocks.

### Fixed test before fitting the new CHEOPS fluxes

There are eleven potential overlaps among the 66 velocity predictions, including HD 189733 from cycle 34. The same quality and period cuts on the rest of the TESS catalog add 51 potential overlaps. Keep these two groups separate and count the full 62 in assessing a peak. Fetch the default light curves for every visit to their hosts except HD 189733. Check the actual sampling before calling any overlap useful.

On each visit remove bad frames and windows of known events. Fit the signed TESS template together with a linear trend, background and two harmonics of spacecraft roll. Repeat with quadratic time dependence. Require ten retained samples inside, thirty outside, at least ten outside on each side of a single sampled event and two spacecraft orbits inside for a primary measurement. For a repeating signal use all its dips in the fit and require at least one bracketed event. Count distinct event numbers and visits separately. Inject the nominal TESS depth into the measured flux. Compare formal, spacecraft-orbit block and displaced-phase errors and use visit scatter as an additional uncertainty floor. A referral needs positive support at separate epochs, robustness to detrending and further checks on stellar variability, blends, known signals and timing uncertainty. One large fitted depth does not establish an orbit.

### Cycle 35 results · 14 December 2026

The [CHEOPS test](CHEOPS.md) measured 36 new predictions at fixed phase, 24 with repeat visits. The strongest gave 2.22 standard errors across a family of 62 possible matches. Neither the phase controls nor the host geometry justify promoting it. The nine known-planet controls passed. An unrelated VizieR velocity table failed during a fresh data replay. Removing that dependency from this photometric test allowed all 294 light curves to be acquired and the tables verified independently.

## Cycle 36 · Extend to Geneva's later releases

A full anonymous [Geneva archive](https://dace.unige.ch/cheops/) query returns 9,062 records, including alternative processings. Collapse to one public light curve per observation and exclude every observation ID in the earlier ESA table. Check whether the January 2024 TOI-669 visit actually covers either transit and whether any HIP 8152 visits are new. For the additional survey targets drop ambiguous six-arcsecond matches, verify FITS times and apply the unchanged cycle 35 procedure. Evaluate the new visits separately before combining any repeat predictions. Retain the full family size and check for low-order rational ratios with known orbital periods. Test an apparent peak against known-event leakage, timing and physical duration before promoting it.

### Cycle 36 results · 14 December 2026

The [Geneva search](CHEOPS.md#independent-check-with-geneva-releases) added 2,695 distinct observation IDs absent from the earlier inventory. We verified 579 additional FITS products. TOI-669 had no exposure during c's predicted transit. We measured 53 fixed predictions including 13 repeat tests. No independent positive result exceeds 1.38 standard errors. The earlier WASP-3 match did not repeat. Across both searches we measured 76 distinct predictions in addition to HD 189733. Fresh public downloads and replays passed for both stages.

## Cycle 37 · Public spectroscopy by position

Check [Geneva spectroscopy](https://dace.unige.ch/) within 0.04 degrees of HIP 8152, TOI-669 and each host from the union of the 66 velocity predictions and 76 new CHEOPS measurements. Use target coordinates, instrument and times to verify identity. Remove alternate processings of known exposures. Prioritize new precision velocities on distinct nights over dense sequences around known transits. Before assessing amplitudes, account for transit and secondary contamination, instrumental offsets, outliers, known planets and activity. Test the frozen phase, both weighting schemes and withheld nights. Keep the survey trial count and independent-instrument tests separate. Use injections and recovery of known planets to check sign and sensitivity.

### Selection before fitting Geneva velocities

Use the full 110-host union as the search base. An initial cone query finds HARPS, ESPRESSO and CORALIE data. Exclude all archived velocities farther than six arcseconds from the matched ExoFOP target, alternate processing, published tables with no unique exposure match and repeated file names. Keep the latest standard POSTDRS_A reduction with DRS quality passing. Treat the all-quality sample as a sensitivity check. Exclude HIP 8152's 26 ESPRESSO observations and the HARPS series on all six cycle 24 hosts from new evidence, even if a later version could include some additional nights.

Require 12 distinct acquisition nights before downloading detailed velocities. Split the instruments by configuration and mode. Remove known primary and secondary windows with the CHEOPS masks, discard modes with fewer than five nights and remove excursions exceeding eight robust standard deviations or eight measurement errors, whichever is larger. Fit hosts with at least 20 remaining nights and at least ten nights beyond the model size. Use separate offsets, a drift and both quadratures for known periods. Keep the original TESS phase fixed. Compare jitter weighting and equal total weight per night. Report the full 142-entry family before collapsing repeated predictions, use 100,000 night sign flips, and require positive amplitudes after omitting any night and a family-adjusted tail below 0.01 under both weights. Retest on the same selection including quality failures as a diagnostic only. Check stellar activity and the recovery of known planets. Any survivor still requires independent validation of host, orbit and competing explanations.

### Cycle 37 results · 14 December 2026

**No new orbit passed the fixed test.** The [cone searches](measurements/spec37_inventory.csv) combined the 66 earlier predictions with 76 CHEOPS measurements. Six occurred in both sets, leaving 136 distinct periods on 110 stars. The [Geneva archive](https://dace.unige.ch/) lists 6,196 spectra near 37 stars. We dropped 18 files more than six arcseconds away. The TOI-669 cone yielded no records. HIP 8152's 26 ESPRESSO shutter times match the 26 spectra used in cycle 1.

The [public query and join](analysis/spectroscopy37_inputs.py) recovered detailed series for 25 targets, matching 4,323 standard velocity products by exposure and instrument. We removed 728 observations from previously searched series and ten CORALIE times differing from the expected exposure midpoint by over 0.01 days. We checked the archive's reduced Julian date against UTC starts plus the half-day conversion and half the exposure. This tolerance allows for light travel time. The archive velocities are in m/s.

The [primary analysis](measurements/spec37_coverage.csv) retains 1,233 measurements on 711 star-nights for 16 predictions around 14 stars. The earlier cutoff of 142 trials remains conservative. The strongest nominal [result](measurements/spec37_screen.csv) comes from WASP-131, at 2.42072 days. Equal night weights give 7.50 ± 3.61 m/s with one-sided tail 0.0185. Jitter weights give 0.57 ± 1.52 m/s with tail 0.3405. Its lone qualifying CHEOPS visit gives 62 ± 691 ppm. Neither method supplies a robust positive measurement. The diagnostic run including failed quality flags adds five predictions and no survivor.

The most precise independent test is at HD 22946. Its 1.90032-day prediction gives −0.64 ± 0.36 m/s on 82 nights. The [control fits](measurements/spec37_controls.csv) recover all three established planets there with positive amplitudes between 1.37 and 1.83 m/s. Overall, eight of twelve controls have nominal tails below 0.01. The HIP 67522 controls are unreliable despite positive fitted values. Some fitted correlation widths exceed 1,000 km/s, indicating failed line measurements. We keep this failure visible. The [line diagnostics](measurements/spec37_activity.csv) report signed responses in each tracer's native units.

Run `sh survey_replay.sh velocities` in [analysis](analysis/). A fresh pull verified the inventory, reference fits, exposure exclusions, controls and injected velocities of both signs. Results depend on the public archive version and the assumed known-planet model.

## Cycle 38 · Search from the spectroscopy archives outward

Query the [ESO raw observation index](https://archive.eso.org/tap_obs/sync) for all HARPS and ESPRESSO science target names. Use valid mean positions within twelve arcseconds of exactly one ExoFOP host for candidate generation only. Require at least 20 indexed exposures and a span over 30 days. Exclude all 110 earlier hosts and apply the cycle 34 TESS cuts. This yields 170 predictions on 128 hosts. Before fitting any velocities, retain the cycle 37 exposure checks, six-arcsecond individual position cut, night selection and two weighting schemes. Use the combined 312-entry trial budget. Require independent host and timing checks on any referral. Examine extreme depths and low-order orbital aliases before interpreting a velocity match.

### Independent checks before fitting the literature velocities

The 14.608534-day signal on TOI-1338 has a 5.3% eclipse and matches the [binary's published 14.6085574-day primary eclipse period](https://arxiv.org/abs/2404.18415). The 10.4671429-day TESS prediction at HD 73583 has the strongest primary tail after that binary. Its HARPS fit is sensitive to which spectra pass the processing flags. Predict a positive 5.04 m/s amplitude in the independent iSHELL, PFS and HIRES velocities in [El Mufti et al., Table 15](https://arxiv.org/abs/2112.13448). Use the TESS epoch without shifting phase. Compare the two known orbits with and without the published 12.2-day rotation and first harmonic. Test all three spectrographs together and remove each in turn. Check the host radius, implied density, duration, control amplitudes and the 312-entry trial budget. Treat this as a follow-up of a subthreshold result.

### Cycle 38 results · 14 December 2026

The [expanded velocity survey](ESO.md) retained 3,453 velocities on 60 more stars. Of 76 predictions, only TOI-1338's known stellar binary passed either threshold. We checked the strongest other result at HD 73583 against three independent spectrographs. They give 0.48 ± 2.86 m/s and the large HARPS signal implies an implausible planet density. TOI-707's 28.987966-day prediction has weak positive ESPRESSO amplitudes under both weighting schemes. The public ASTEP photometry covers b and misses the 28.988-day window. Fresh replays of stages 37 and 38 passed, including the original literature PDF and both ASTEP bands.

## Cycle 39 · Test the TOI-707 transit before interpreting the velocity

Refresh the HIP 8152 and TOI-669 public inventories first. For TIC 167342439 use period 28.98796579972 days, epoch BJD 2458336.045920192, duration 2.44146 hours and 185 ppm depth. Rebuild the event list from the public TESS exposures, including non-detections. Identify any sectors beyond the selection baseline before looking at their flux. Separate them from repeats of the discovery observations. Test the fixed template in raw and corrected flux, compare absolute event times against the 52.8 and 17.5-day windows and spacecraft gaps, and check whether a small number of events dominate. Look for contaminating stars in difference images, compare aperture depths, try shifted controls at the same coverage, inject 185 ppm and recover b. Search for independent observations including off-target coverage and published follow-up under alternative identifiers. A failed repeated detection at adequate precision or a localized contaminant would demote this signal. A positive result would require independent validation.

### Cycle 39 selection before fitting the TESS depths

The 37 two-minute SPOC sectors span 2,720.58 days with valid flux, consistent with the 37 sectors and 2,720.57 days in the source catalog. Treat every one as discovery data. TESSCut lists four more sectors. Check their physical detector coordinates and illumination separately. Sector 37 has a QLP product and a cutout on the detector edge. Do not pool it with the primary sample.

Use all integer epochs between first and last data. Fit the original trapezoid (16% ingress), a local intercept and linear trend within eight hours of center. Fit raw aperture and pipeline-corrected light curves separately. Require quality zero and finite positive flux and uncertainties in both, discard other predicted transits with a 24-minute margin, and require at least half the predicted duration sampled plus 30 exposures before and after. Keep a record of gaps and rejections. Compare quadratic baselines and the published 52.8-day transit. Estimate error with formal weights, 30-minute residual blocks and event scatter. Inspect leave-one-out depths, elapsed-time halves and event-to-event consistency. Use displaced ephemerides on the same data with the original windows removed, and inject the predicted signals before interpreting sensitivity. Verify the signed response on pixels against b and the astrometric position. A source position based on only a few noisy difference images will not establish the host.

### Cycle 39 results · 14 December 2026

The refreshed HIP 8152 inventory matched all 19 saved entries. The TOI-669 archive checks yielded no new independent series. For TOI-707 the [TESS and pixel replay](TOI707.md) recovered 248 ± 31 ppm, with 25 positive depths in 27 qualifying windows. No additional sector gave an independent event. A faint star 7.78″ southeast remains viable. This advances a localization test, with no change to confirmation status.

## Cycle 40 · Independent observations of TOI-707 and possible blends

The initial Gaia crossmatch shows a changed identifier and no central candidate transit. Verify using position, proper motion, detector times and a timing margin. Count usable epochs by source and measure the nearest coverage. At the fixed ephemerides fit the independent Gaia velocities with offsets, b and TOI-707.02, and test signed 1 m/s injections. Check WISE and NEOWISE at the same times with per-season baselines, actual exposure uncertainties and injections. Check LCO by footprint and request. Compare the measured SOAR contrast curve and nearby TESS-band flux ratios with the eclipse needed to reproduce 248 ppm. A resolved eclipse would demote the candidate. Missed windows, weak velocity limits and insufficient imaging contrast cannot favor a planet.

### Cycle 40 results · 14 December 2026

[Independent measurements](TOI707.md#do-other-telescopes-see-the-dip) include 38 Gaia velocities with a 199 m/s amplitude error and eight NEOWISE events with at least 7,330 ppm depth uncertainty. Gaia and LCO missed the 28.988-day transit. SOAR's curve does not reach the contrast needed to exclude a faint eclipse. The southeast Gaia neighbor would need to lose roughly 80% of its own light in the fitted pixel model.

## Cycle 41 · Test a deep eclipse and use the two independent CHIRON nights

Keep all periods, epochs, masks and event selection fixed. Use the 27 candidate windows to test odd and even depths, a circular secondary eclipse half an orbit later and the shape of a diluted eclipse. Compare a small occultor on the published star with a dark companion, an equal-brightness binary and an unrestricted dilution case. Include finite ingress, phase and time sampling. At the two nearest Gaia stars require the measured TESS flux share, then stress that assumption. Check injection recovery, control planet b, aperture choice and sensitivity to removing individual events. A fit to the discovery time series cannot give a population false positive probability.

Independently extract the change in velocity between the CHIRON nights. Use order splits, within-night pairs, telluric lines and shifted spectra to estimate reliability. With only two nights, report the expected projection of each of the three clocks and what size signal could have been seen. Do not infer an independent orbit. Refresh the priority inventories and look for unused data on the most promising systems.

### Cycle 41 extension · Sector 37

The sector 37 QLP light curve ends before the predicted event, but the full-frame cutout extends beyond it. Fifteen quality-zero midpoints fall in the candidate window. The stellar center lies about 2.5 pixels beyond the first science column. The edge columns contain some flux near its predicted row. Test whether these exposures have useful power. Use the closest calibrated pixel response, a local sky level and gradient, and repeat with a narrower group of pixels. Fit the fixed template integrated over ten minutes, compare both signs of a 185 ppm injection, and compute a best-case photon limit. A nominal flux deficit in an uncalibrated wing cannot establish an independent transit.

### Cycle 41 results · 14 December 2026

All 19 HIP 8152 inventory entries still match. The TOI-669 TESS, ESO, HIRES, KPF, NEID, CHEOPS, Gemini and ExoFOP checks supplied no new series. Zenodo returned errors for two searches and the MAST cross-mission query timed out. [The shape test](TOI707.md#does-the-shape-distinguish-a-planet-from-a-deep-eclipse) weakens some binary models, while a compact source behind a larger star fits the data. The unselected sector 37 exposures and independent CHIRON spectra lack the required precision. Keep TOI-707 as an unresolved signal.

## Cycle 42 · Test the four remaining TOI-669 blends across the red detector

Recheck independent data first. The original HIRES detector has ten orders with archived wavelengths. Six remain outside the previous tests, near 6858, 6992, 7132, 7278, 7588 and 7925 Å. Freeze the previous GJ 887 template predictions at 5 km/s orbital amplitude, 10 or 20 km/s projected rotation, 0 or 2.5 km/s offset. Test both the faintest required and the photometry-fitted light. Decide usable wavelength intervals by coverage, raw traces, reference quality and terrestrial contamination before looking at the signed amplitudes. Use an independent telluric reference if available. Inject the moving lines, keep shared visits together, check season and wavelength sensitivity, and report failures. Reusing Keck visits can constrain an explanation but adds no independent instrument.

### Cycle 42 selection before fitting the blend amplitudes

The direct ESO search returned 26 ESPRESSO, two FEROS and two UVES spectra for HIP 8152. All 29 TOI-707 spectra were already counted in the coverage table. VISTA has eight image products near TOI-669, at least 56 hours from a predicted transit. There are still three FEROS visits. The search also found high signal-to-noise spectra of Achernar, Regulus and Altair. After removing their barycentric corrections the deepest empirical absorption agrees with the 70 strongest oxygen and water lines in the 682–781 nm interval to within 1 km/s. The GJ 887 ESPRESSO spectrum stops short of the last order, so use the same FEROS comparison star for all six.

Use a fixed mask for every visit. Exclude any line with median transmission below 97% in the three hot stars and expand the exclusion to cover velocities from −45 through +90 km/s for Earth motion, template alignment and rotational broadening. Require 180 retained samples per region, a masked stellar correlation of at least 0.45, absolute shift below 10 km/s and at least 40 successful visits per region. The first exposure fixes trace starting columns. Combine usable regions with night and season errors, compare each omitted region, and inject both allowed levels through registration. Test positive and reversed orbital phase. Require a discrepancy exceeding three estimated errors on the minimum flux with good injection recovery and consistent wavelength splits to demote a blend. The observations share the original Keck dates.

### Cycle 42 results · 14 December 2026

The [masked Keck test](TOI669.md#do-the-remaining-red-orders-rule-out-the-rotating-stars) recovered 99.0–99.6% of the predicted injections in five retained regions. Best-fit light predictions exceed the measurements by 3.15–3.94 estimated errors. At the minimum light needed to shift the velocity, only one of four differences exceeds three. All fall below two if the 7,132 Å region is removed. The 7,588 Å region gives unusually positive amplitudes. No blend passes the full exclusion rule.

## Cycle 43 · Is the 7,588 Å excess tied to atmospheric absorption?

Use the identical 55 Keck visits and fixed orbital predictions. The retained interval ends at 7,592.3 Å just blueward of the oxygen A band. Check the blue and red halves separately and remove the 5 and 10 Å nearest the band. Fit linear and quadratic heliocentric velocity terms and an empirical atmospheric model to both signals and injections. Check the five seasons, the influence of individual visits, a reversed orbit and a sky-only simulation. Repeat on the 7,132 Å comparison region and all usable orders. An effect confined to a few lines, seasons or Earth velocities cannot identify another star. Do not count these checks as fresh evidence of a planet.

### Cycle 43 results · 14 December 2026

[Earth-motion and sky fits](TOI669.md#does-the-7588-å-excess-follow-earths-velocity) reduce the excess near the oxygen band. Both 20 km/s models differ from the measured light by more than three error estimates in each omitted-region fit with the correction applied. This conclusion depends on an analysis motivated by the original discrepancy. The slower models still depend on a single wavelength region.

## Cycle 44 · Astrometric test during the TOI-669 Gaia event

Two DR4 crossings near BTJD 1122.172 have accepted along-scan coordinates on seven and six detectors. Their scan angles differ by just 0.26 degrees. Before fitting any in-event residuals, hold out their entire observing group. Fit position, proper motion and parallax to the remaining crossings, removing b, grouping by one-day gaps and checking duplicate times and detector quality. Use withheld control groups for scatter, including pairs of visits from the same group. Compare the observed residual with an on-target transit and with injected 484 ppm losses displaced by 10–300 milliarcseconds. Check a lower depth, timing uncertainty and response to a secondary in Class 0 images. Report the constrained projection only. This is one independent event shared with the existing Gaia photometry.

### Cycle 44 results · 14 December 2026

The [astrometric holdout](TOI669.md#where-did-gaia-see-the-loss-of-light) gives −5 microarcseconds in the common scan direction. The empirical scatter is 33 microarcseconds. The largest predicted displacement in the image response model is smaller than this. These two Gaia observations cannot distinguish a close blend from an eclipse of the target.

## Cycle 45 · Can the Gaia brightness change survive simultaneous comparisons?

The region 620 epoch photometry group has 23,098 sources matched within two spacecraft minutes of at least one TOI-669 crossing, including 317 objects with a measurement between G=9 and 13. Before measuring the comparison signal, use the median of stable G=9–13 stars in the same field of view and time window. Check matching by detector row and acquisition flag, separately. Remove the target and eight prior neighbors from reference and check pools. Reserve a third of the other stars by identifier and withhold each tested date group, excluding the predicted event and b from calibration. Require at least eight training visits and trim the highest quarter of reference scatter. Require at least five references per estimate. Examine validation scatter before interpreting the event. Report all methods, including any that make the noise worse. Use paired off-transit groups with the same time separation, inject 484 ppm into the two target samples alone, and do not claim independent confirmation from a single event.

### Cycle 45 results · 14 December 2026

[Simultaneous field photometry](TOI669.md#did-other-stars-dim-at-the-same-time) gives 1,142 ppm compared with a control RMS of 888 ppm. One of 19 control pairs gives an equally large or larger depth. The reference selection is independent of the injected target signal. The correction does not establish the transit. Cycles 39–45 leave HIP 8152 d, TOI-669 c and the distinct 28.988-day TOI-707 signal unconfirmed.

## Cycle 46 · Can the 2010 VISTA observations constrain the TOI-669 field?

Check new public HIP 8152 and TOI-669 time series and literature first. The 2010 VISTA Hemisphere Survey images near TOI-669 precede the Keck images and offer a proper motion baseline. Search by image footprint as well as pointing. Check whether the target actually falls on an active chip, whether it saturates and whether usable pixels cover the expected location of the Keck feature. Freeze the measured 0.338″ separation and the existing sky transformation. Propagate the background and common-motion cases separately, using the same velocities and parallax as the Gaia test. Use field-star profiles and injections at both the inferred infrared contrasts of the surviving blends and the measured Keck feature. Check the epoch coverage of any additional products. If the relevant region is saturated or the injection test fails, do not treat a missing detection as evidence. Prioritize independent visits over reusing Keck data.

### Cycle 46 geometry and model choices

The eight products selected by pointing have no active chip at TOI-669. The footprint query returns 24 other products. Use the 16 multiextension stacks as the working sample. Keep the eight mosaics separate because they reuse stack data. The direct target positions show bright nonlinear cores. The seeing spans approximately 0.8 to 2.7 arcseconds. Compare a source moving with the target at 0.338″ to the fixed background track near 1″. For the primary test, exclude the entire core out to the furthest central pixel at 20,000 ADU. Check 17,000 and 24,000 ADU too. Estimate local profiles from separate unsaturated stars. Fit the host wings and a constant sky, allowing small position offsets. Check 24 directions at each separation and inject 0.6%, 1% and 4% of the host light into the usable wings with independent star profiles. Compare the K-filter results to the unconfirmed Keck feature and the approximate infrared contrasts of the GJ 887 models. Require recovery across field stars, a consistent location across epochs and stability to the mask before attributing any residual to a companion.

### Cycle 46 results · 14 December 2026

A fresh [HIP 8152 inventory](measurements/inventory.csv) matched all 19 entries. The [ESO footprint screen](measurements/vista46_fields.csv) identified 51 image products across three targets. None had a midpoint in the predicted windows. [VISTA profiles](TOI669.md#could-vista-separate-a-background-star) place both proposed locations inside the primary mask on both nights. Under this mask the refitted Ks injections on the background track recover 0 of 41 examples at 0.6%, 0 of 41 at 1% and 32 of 41 at 4%. There is no secure source detection or robust exclusion. Keep all three signals unconfirmed.

## Cycle 47 · Next independent test

Check for new HIP 8152 observations and literature before any further image fitting. The footprint screen found ten VST-ATLAS OmegaCAM products for TOI-669, including optical observations in 2012, 2013 and 2018. Test whether a detector covers each predicted position and whether the usable pixels have the sensitivity to separate it. Propagate the two Keck tracks without optimizing the positions. Measure star recovery with independent profiles before interpreting any feature. Require replication across epochs. If saturation makes the central test ineffective, stop fitting these images. Prioritize new time series, then test whether empirical stellar templates other than GJ 887 can distinguish the two remaining 10 km/s blend examples. Reusing spectra for a blend test does not independently establish an orbit.

### Cycle 47 geometry and additional search

The latest HIP 8152 refresh matched all 19 inventory rows. A raw ESO science search by location within 0.065° in each coordinate found the expected 26 ESPRESSO, two FEROS and two UVES spectra at HIP 8152 and three FEROS spectra at TOI-669. TOI-707 returned 29 ESPRESSO files and **two additional EMMI spectra**. Check the intended star against Tycho, TIC and SIMBAD, then calculate the velocity difference expected during the 24 minutes between these exposures. Allow a free EMMI offset. On this baseline a single zero point cannot be shared with ESPRESSO. Do not fit velocities if even the most favorable phase cannot give a useful test.

The ten VST-ATLAS files include three u-band images below 17,000 counts and several saturated images. Before fitting the predicted companion, reserve every third reference profile and use the VISTA procedure with thresholds of 40,000 ADU and 30,000 and 50,000 ADU as checks. On unsaturated images use all central pixels and compare exclusions of 1.5 and 3 pixels in radius. Skip stamps truncated by a detector edge or where the 40,000 ADU mask extends past ten pixels. Inject 500, 1,000, 5,000, 6,000, 10,000 and 40,000 ppm. The two remaining GJ 887 examples have about 4,000 ppm at 800 nm. Their approximate blackbody colors predict only 500 ppm in u and about 4,700 ppm in z. A test at 6,000 ppm alone would be inadequate.

### Cycle 47 results · 14 December 2026

The [raw exposure census](measurements/emmi47_inventory.csv) and target headers locate [two EMMI spectra of TOI-707](TOI707.md#do-the-2007-spectra-test-the-orbit). At the measured ESPRESSO amplitude the largest possible velocity difference between the two EMMI epochs is 0.00334 m/s. They cannot test the orbit with an independent instrument offset. A separate literal-name search on arXiv and Zenodo included the hyphenated and spaced TOI numbers. No arXiv entry was returned by those strings. The Zenodo results were the same [two HIP](https://doi.org/10.5281/zenodo.24422474) [records](https://doi.org/10.5281/zenodo.24923376) and [Fraser's TOI-669 result](https://doi.org/10.5281/zenodo.24605133). Name searches can miss catalog aliases.

[Three unsaturated VST-ATLAS u images and three usable sets of outer pixels](TOI669.md#what-did-the-unsaturated-optical-images-show) did not recover either proposed companion at the approximate optical contrasts of the two remaining models. An additional fit allowing up to 2 pixels of displacement after one z image hit the boundary did not change that outcome. Further fitting of these saturated images has low priority. HIP 8152 d, TOI-669 c and the distinct TOI-707 signal remain unconfirmed.

## Cycle 48 · Next test

Refresh the HIP 8152 observations first. The EMMI result shows why raw observation indexes deserve a separate search. Check the southern high-resolution archives by position and alias, starting with the Anglo-Australian Telescope and UCLES. The earlier GALAH catalog check and the Data Central table list do not establish the coverage of the raw archive. Check access against a known populated field. For every available series, verify identity, observation dates and detector mode. Remove repeated visits, fit a separate offset for each instrument configuration, and estimate sensitivity from published errors or repeated standards at the fixed transit phase. Retain even a short time series if the expected phase changes are measurable. If these searches fail to add useful epochs, use independently observed cool stars to test how template mismatch affects the remaining 10 km/s TOI-669 blends, especially at 7,132 Å.

### Cycle 48 scope and decision rule

Cross-match the Wittenmyer (2024) recovery table by position with τ Cet and μ Ara as controls. Use separate counts for the raw AAT archive. If controls fail, report unavailable coverage. Check Data Central, LAMOST, RAVE, SkyMapper and CADC. Use the survey velocities and errors, not a shared offset across different instruments. Compare the two identified RAVE measurements of TOI-707 with the predicted difference at the original phase. Check sensitivity to either sign of the signal and to a free offset. Compare a secondary maximum over all phases for the same amplitude. Treat a single visit as having no velocity leverage after removing its own offset. Keep absolute velocity discrepancies as diagnostics.

## Cycle 49 · Two nights at Gemini North

The [direct Gemini search](https://archive.gemini.edu/jsonsummary/ra=158.90066/dec=-5.18168/sr=300) locates five paired sequences of TOI-669 on 7 June 2019 and five more on 15 February 2020. Only the second date appears in the Gemini curves used earlier. Use all [target cubes and nearby HR comparison cubes](analysis/gem49.tsv), checking timestamps and detector identity. The first date is within three days of Keck. Freeze the two Keck tracks and the cycle 6 detector power calculation before measuring the fringes. Look for a companion that produces an excess in both alternating subsets. Without verified sky orientation, search the full annulus within 0.025″ of each predicted separation and allow a 180° ambiguity. Use the maximum of the weaker of the two scores at each pixel. Check against rotated halves and same-night HR stars, keeping any correlated artifacts in the controls. Require replication for any credible detection. Check empirical sensitivity to idealized modulation in both cameras at 36 orientations. Include 484, 1,000, 4,000, 6,000, 10,000 and 40,000 ppm, smaller separations of 0.05″, 0.10″ and 0.20″, and ±3% plate scale sensitivity on the prediction. No Keck association can be established from a radial coincidence alone. A missing fringe cannot exclude companions whose injections fail.

### Cycle 48 results · 14 December 2026

All 19 HIP 8152 inventory rows matched. The [southern archive search](SOUTHERN.md) located five independent spectroscopy visits at TOI-669 and TOI-707. No optical or infrared image with usable timing overlapped the predictions in the checked SkyMapper or non-TESS CADC results. All 203 AAPS stars were identified. The raw AAT service timed out even for controls. RAVE would need about 1,250 times better amplitude precision to reach one standard error on the TOI-707 prediction.

### Cycle 49 quality checks before measuring the target

The 2019 target pairs use clear filters. Both 2020 channels match the published curves. Use the appropriate cycle 6 camera scale as an approximation, reporting clear observations separately. Exclude comparison cubes with saturated pixels or mismatched filters. Use all 1,000 frames of each science cube, splitting the five cubes into alternating groups for the main test. For a single comparison cube, split the frames. Normalize each half by its own annular median and robust scatter. Set a diagnostic cutoff at the largest of five robust scatter units, the strongest matched comparison star and the 99th percentile of relative rotations of one target half. For injections require a peak above this cutoff within two pixels of the injected axis, counting either symmetric sign. Check a 50% response as a stress test for the idealized modulation.

### Cycle 49 results · 14 December 2026

[Both Gemini epochs](TOI669.md#did-gemini-see-the-keck-feature-on-either-night) fall outside the predicted transit. None of the 36 ring searches and scale checks passes. All three known binary controls do. Halving the assumed response reduces recovery at 4,000 ppm in the 2020 red arm at 0.338″ from 36 to one of 36. The new check leaves the TOI-669 host unresolved.

## Cycle 50 · Is the cool-star result sensitive to the reference star?

We searched the ESO reduced spectrum index around 56 SIMBAD entries and identified 416 unique nearby FEROS products. For each M0–M2 dwarf with a plain luminosity class V and maximum archive S/N of at least 65, take the highest S/N spectrum. The [eleven inputs](analysis/cool50.tsv) include a second exposure near GJ 887. Proximity need not mean correct identity. Check at least seven of nine spectral windows against TOI-669, with cross-correlation above 0.25, a spread below 1.5 km/s, and relative velocity within 5 km/s of the SIMBAD difference from GJ 887. Retain rejected cases in the coverage table.

Keep the original stellar colors, required fluxes, 10 km/s rotation, two velocity offsets, 55 nights, atmospheric correction and five wavelength regions from cycle 43. For each template use the same lines for injection and recovery. Measure the effect of recovering a different input with the original template. Include reversed velocities, omit each wavelength range separately and check whether any result is robust to removal of 7,132 Å. Only claim tension across this test if all viable templates remain more than three empirical errors below the required light for every omission. This diagnoses template sensitivity under fixed blend assumptions. It does not recalculate the full stellar model or add new time sampling.

### Cycle 50 results and pause · 14 December 2026

**Research stopped at the user's request.** [Saved objective, restart prompt and verification instructions](../HANDOFF.md). No planet is independently confirmed. No candidate was ruled out by this cycle.

[The template test](TOI669.md#does-a-different-cool-star-change-the-conclusion) recovered the original analysis. Ten additional usable spectra include one other GJ 887 exposure. The GJ 667 pointing is a mismatch control. All 22 included forward fits weaken below three estimated errors when 7,132 Å is withheld. A different spectrum therefore does not resolve the two remaining blend examples. The comparison adds no new TOI-669 velocity dates.

The next cycle has not started. After explicit resumption, refresh the HIP 8152 inventory first, then follow the [handoff](../HANDOFF.md#first-test-after-resumption). Retain the requirement for independent target observations.
