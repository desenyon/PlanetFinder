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

## Spectroscopy

| Test | Distinct observations in fit | Fixed-phase semi-amplitude (m/s) |
| --- | ---: | ---: |
| ESO ESPRESSO and Keck HIRES | 120 | 0.803 ± 0.322 |
| Same observations with DACE standard ESPRESSO reduction | 120 | 0.663 ± 0.330 |
| Same observations with DACE atmospheric correction | 120 | 0.666 ± 0.330 |
| Gaia DR4 alone | 20 | 284 ± 273 |
| ESO, Keck and Gaia | 140 | 0.803 ± 0.322 |

All fits use the three transit clocks, per-instrument offsets and jitter. The 52 Geneva [DACE](https://dace.unige.ch/radialVelocities/) entries match the ESO header provenance for 26 exposures exactly. Each reduction was tested separately. Keck archive exposure times and two published velocity tables match 94 HIRES measurements one-to-one. The [Hobson et al. paper](https://arxiv.org/abs/2605.27002) describes 95, but both public tables contain 94 for this star. The 20 new Gaia velocities carry very little weight at this scale. [Fit summary](measurements/independent_rv.csv)

Two VLT/UVES spectra from program 115.27VJ.001 sample almost the same velocity of the candidate. At the nominal amplitude its predicted change was only −0.069 m/s. Matching 47 wavelength intervals after barycentric correction gave a median shift of −39.5 m/s with 20.1 m/s robust scatter across intervals. The blue and red medians differ by about 21 m/s. The [injected 100 m/s shift](measurements/uves.csv) tests the numerical estimator only. This pair cannot test a sub-metre-per-second orbit. Two raw FEROS frames from 114.27SJ.001 have matching commanded coordinates and target name BD−19 302. They lack calibrated velocity measurements in this analysis and were excluded from the fits.

Public queries for Keck KPF, NEID, ZTF, HST and NASA's SuperWASP and KELT time series returned no matching entries under the saved filters. Archive coverage varies. See the [query manifest](analysis/followup.tsv) for search limits.

## Reproduce the follow-up

From hip8152/analysis in the [project environment](README.md), install PyArrow and run the follow-up separately from the original simulation. Linux gzip is used to read FEROS files.

```sh
python -m pip install pyarrow==26.0.1
sh followup.sh
```

The scripts download only public data. [Gaia byte ranges](analysis/gaia_groups.tsv) identify the relevant Parquet row groups in DR4 region 832. The downloader verifies their hashes before keeping the target rows. VizieR and IRSA add request dates and metadata that can change the response checksum. Inspect warnings and compare the numerical checks. All downloaded observations stay under the ignored raw directory.

Sources include ESA Gaia and DPAC, ASAS, NASA/IPAC IRSA AllWISE and NEOWISE, the Keck Observatory Archive, VizieR, ESO and DACE. The public inputs and compact derived results are sufficient to repeat the measurements without any personal account.
