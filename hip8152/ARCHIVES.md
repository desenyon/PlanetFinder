# Independent observations of HIP 8152

**14 December 2026.** The 5.839-day signal remains a statistically compelling candidate. The new observations are too noisy to establish a transit independently. Two alternate reductions weaken the radial velocity evidence from 2.49σ to about 2.0σ. The earlier [false-positive calculation](README.md) compares astrophysical scenarios within its model and excludes instrumental artifacts.

## Optical and infrared photometry

We tested the [fixed TESS prediction](CONFIRMATION.md) before adjusting any timing. The expected depth is 187 ± 28 parts per million (ppm) in TESS. A depth consistent with both zero and 187 ppm cannot establish whether a transit occurred.

| Archive and band | Accepted visits | Distinct predicted events sampled | Fitted depth ± scaled formal error (ppm) |
| --- | ---: | ---: | ---: |
| Gaia DR4 G | 66 | 2 | 788 ± 900 |
| Gaia G with all nine astrometric field processing flags zero | 37 | 1 | 713 ± 1,169 |
| ASAS-3 V | 443 | 15 | −6,319 ± 6,966 |
| AllWISE W1 and W2 | 26 per band | 0 | No coverage |
| NEOWISE W1 | 325 | 6 | −1,492 ± 5,680 |
| NEOWISE W2 | 326 | 6 | −9,234 ± 7,759 |

Gaia DR4 source 5140454049422547200 crossed the field 4.2 minutes before one predicted center and 93.0 minutes after another. The second timing falls near egress, where even a modest timing error matters. These are snapshots. Each matched nine detector windows. The windows within a visit, Gaia's color bands, the alternate Gaia cut and simultaneous infrared bands are correlated. None are counted as separate confirmations. None of 84 Gaia astrometric records was flagged as blended or multi-peaked. This does not exclude an unresolved star.

The [photometry script](analysis/independent_flux.py) converts barycentric TCB, heliocentric dates and MJD UTC to BTJD, approximating the ground and infrared observer at Earth's center. It masks b and c, fits a fixed trapezoid with separate baselines by ASAS field or infrared observing season, and scales errors up when reduced chi-squared exceeds one. Coverage counts use the nominal duration and omit timing uncertainty. Noise correlations, scan dependence and color differences can further limit sensitivity. [Full summary](measurements/independent_flux.csv)

The [SPHEREx follow-up](GOALS.md#cycle-9-results--14-december-2026) found two usable infrared snapshots of a single event. Their comparisons at matched wavelengths have much larger scatter than the expected signal. See also the [Gaia epoch spectra and astrometry](GOALS.md#cycle-8-resumed--14-december-2026).

[Hipparcos and Tycho](GOALS.md#cycle-13-results--14-december-2026) add sparse measurements with depth uncertainties of at least 19,035 ppm. The three GALEX visits all missed the predicted windows.

The [Gaia field comparison](GOALS.md#cycle-16-results--14-december-2026) groups 66 records into 63 separate crossings, of which 62 survive the b/c mask. It gives 774 ± 918 ppm. The table above preserves the earlier analysis for comparison.

## Spectroscopy

| Test | Distinct observations in fit | Fixed-phase semi-amplitude (m/s) |
| --- | ---: | ---: |
| ESO ESPRESSO and Keck HIRES | 120 | 0.803 ± 0.322 |
| Same observations with DACE standard ESPRESSO reduction | 120 | 0.663 ± 0.330 |
| Same observations with DACE atmospheric correction | 120 | 0.666 ± 0.330 |
| Gaia DR4 alone | 20 | 284 ± 273 |
| ESO, Keck and Gaia | 140 | 0.803 ± 0.322 |

All fits use the three transit clocks, per-instrument offsets and jitter. The 52 Geneva [DACE](https://dace.unige.ch/radialVelocities/) entries match the ESO header provenance for 26 exposures exactly. Each reduction was tested separately. Keck archive exposure times and two published velocity tables match 94 HIRES measurements one-to-one. The [Hobson et al. paper](https://arxiv.org/abs/2605.27002) describes 95, but both public tables contain 94 for this star. The 20 new Gaia velocities carry very little weight at this scale. [Fit summary](measurements/independent_rv.csv)

Two VLT/UVES spectra from program 115.27VJ.001 sample almost the same velocity of the candidate. At the nominal amplitude its predicted change was only −0.069 m/s. Matching 47 wavelength intervals after barycentric correction gave a median shift of −39.5 m/s with 20.1 m/s robust scatter across intervals. The blue and red medians differ by about 21 m/s. The [injected 100 m/s shift](measurements/uves.csv) tests the numerical estimator only. This pair cannot test a sub-metre-per-second orbit. Two raw FEROS frames from 114.27SJ.001 have matching commanded coordinates and target name BD−19 302. [Cycle 14](GOALS.md#cycle-14-results--14-december-2026) recovered the two spectra and their simultaneous lamp measurements. The velocity difference has a formal error of 24.3 m/s. They remain excluded from the joint fits.

Public queries for Keck KPF, NEID, ZTF, HST and NASA's SuperWASP and KELT time series returned no matching entries under the saved filters. Archive coverage varies. See the [query manifest](analysis/followup.tsv) for search limits.

[RAVE DR6](GOALS.md#cycle-17-results--14-december-2026) adds one independent 2007 measurement. The earlier catalog releases report that same observation. It cannot constrain the planet amplitude with a free instrumental offset.

Seven CHIRON spectra from three nights were matched order by order to the first UVES spectrum after barycentric correction and approximate smoothing to the CHIRON resolution. Median scatter among the 19 orders ranged from 66 to 261 m/s by night. For two TRES observations the medians of the reported velocity estimates differed by 19 m/s in absolute value. The predicted candidate-only changes for both instruments were below 1 m/s. These [additional spectra](measurements/line_test.csv) provide no precise mass constraint. The TRES report values are diagnostics from the same spectra. They are not independent exposures.

A [same-night comparison with other Keck stars](GOALS.md#cycle-11-results--14-december-2026) found no reliable correction. The [HIRES spectra during predicted transits](GOALS.md#cycle-12-results--14-december-2026) showed no repeatable line-depth change. These checks reuse the 94 Keck exposures.

The [Gaia calcium lines](GOALS.md#cycle-18-results--14-december-2026) show a weak secondary peak that misses the search threshold. In a [test at its precise predicted velocities](GOALS.md#cycle-19-results--14-december-2026), both Keck and VLT disfavor a spectral twin contributing 5.76% of the light inside the apertures. This test reuses spectra from the table above.

## Could another star produce the dip?

A complete eclipse would need a star at most 9.32 magnitudes fainter in the TESS band to produce a 187.1 ppm dip, assuming equal aperture throughput. We tested this possibility at the locations from the two TESS pixel fits using [Palomar PHARO](https://exofop.ipac.caltech.edu/tess/get_file.php?id=6124) and [Legacy Surveys DR10](https://www.legacysurvey.org/viewer/?ra=26.2093&dec=-18.4014&layer=ls-dr10&zoom=16).

| Test region | Recovered out of 1,000 injected sources at the complete-eclipse limit | Local maxima above threshold in the real image |
| --- | ---: | ---: |
| PHARO, radius 1.00″ | 19 | 0 |
| PHARO, radius 2.00″ | 210 | 3 |
| PHARO, radius 4.47″ | 966 | 0 |
| PHARO, radius 6.00″ | 969 | 0 |
| DR10 i, within 4″ of the displaced peak 4″ west and 24″ south | 1,000 | 0 |

The two larger offsets lack an obvious source of the required brightness under the tested assumptions. The inner region is ambiguous. The three maxima near 2″ lie close to the detector axes, including a symmetric pair. The pattern suggests diffraction structure. We cannot classify them as companions or exclude stars there. The optical image saturates at the target and was used only for the distant peak.

The [injection test](analysis/image_checks.py) measures the response at the known injected position with a threshold of five times the local robust scatter. It samples real backgrounds and random subpixel shifts with a fixed halo subtraction. The Palomar filter uses the central star profile and annuli with half-width 0.12″. The DR10 filter uses a nearby star and nanomaggy fluxes. Assumptions include the same contrast in Brackett gamma and TESS, or the same apparent magnitude in i and TESS, and stable point-spread functions. The percentages are conditional recovery fractions, not confidence levels or a new false-positive probability. [All brightness tests](measurements/image_checks.csv)

The [resolved-neighbor test](GOALS.md#cycle-15-results--14-december-2026) uses Gaia G measurements of the three nearest TIC neighbors at the predicted times, followed by a simultaneous fit to TESS difference images. A neighbor at about 90″ could in principle cause enough dimming in some sectors. Its own Gaia measurements and the TESS pixels at its location disfavor that explanation.

## What happens with a calibrated TESS detector model?

The signal is compatible with a source on HIP 8152. The data distinguish the star from the previously suspected position 24.3″ away more effectively than they distinguish it from a close companion.

We replaced the shifted median star image in the earlier test with 20 [TESS pixel response calibration files](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/). Four detector locations bracket each target position. We interpolated their responses, fitted the bright star in each sector, then compared transit difference images against a grid extending to ±60″. We estimated the pixel noise covariance on one half of each sector and simulated noise using off-event patches from the opposite half. We then reversed their roles. All real transits were used in both runs.

| Noise training data | Best offset east, north | Depth fitted on HIP 8152 | On-target simulations with at least this much improvement from moving the source |
| --- | ---: | ---: | ---: |
| First half of each sector | −1″, −6″ | 182 ppm | 656 / 2,000 |
| Second half of each sector | +4″, −1″ | 171 ppm | 1,123 / 2,000 |

The 4.1–6.1″ fitted displacements are ordinary in on-target simulations. For b and c the same procedure found offsets of 2.0–3.2″. In simulations with a 187.1 ppm dip placed 4″ west and 24″ south, just 5 of 10,000 and 0 of 10,000 trials favored the center over that displaced position as strongly as observed. At 4″ east and 2″ north, those counts rose to 1,460 and 1,689. We cannot resolve this closer alternative. The summary tables give the [position scan](measurements/positions.csv) and [fixed positions](measurements/location_trial.csv). Positive score differences favor the displaced position.

These are retrospective model checks. The locations were chosen using the original measurements. The same observed events enter both runs, off-event patches can overlap, the response varies with stellar color and the noise samples are finite. The simulated fractions are neither posterior probabilities nor independent detections.

### A separate reduction of TESS observations

The MIT Quick-Look Pipeline full-frame light curves from sectors 3, 30 and 97 yield **197 ± 44 ppm** in 12 usable windows at the frozen timing. The small and large apertures give 170 ± 76 ppm and 204 ± 47 ppm. This agrees with the 187 ± 28 ppm SPOC measurement. The exposures overlap, so the significances cannot be combined. The [table](measurements/qlp_check.csv) uses sector 0 for the combined fit and the older KSPSAP names for the corresponding DET columns in sector 97. We used the original 501 time shifts to estimate uncertainty inflation and did not adjust for selection across the original search.

## Reproduce the follow-up

From hip8152/analysis in the [project environment](README.md), install PyArrow and run the follow-up separately from the original simulation. Linux gzip is used to read FEROS files.

```sh
python -m pip install pyarrow==21.0.0
sh followup.sh
```

The scripts download only public data. [Gaia byte ranges](analysis/gaia_groups.tsv) identify the relevant Parquet row groups in DR4 region 832. The downloader verifies their hashes before keeping the target rows. VizieR and IRSA add request dates and metadata that can change the response checksum. Inspect warnings and compare the numerical checks. All downloaded observations stay under the ignored raw directory.

Sources include ESA Gaia and DPAC, ASAS, NASA/IPAC IRSA AllWISE and NEOWISE, the Keck Observatory Archive, VizieR, ESO and DACE. The public inputs and compact derived results are sufficient to repeat the measurements without any personal account.
