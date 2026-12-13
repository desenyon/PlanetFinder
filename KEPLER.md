# A 3.145872-day dip in the Kepler-334 field

**13 December 2026 · Unconfirmed signal · No verified discovery or priority claim**

A short, repeating loss of light survives the reserved observations, a separate extraction of the pixels, and a check of the one-minute data. An eclipsing binary remains plausible. Even if the signal is planetary, the available data do not establish which star it orbits.

![Time series, reserved observations, timing controls and scenario weights](results/k4/kepler334.png)

## What repeated

The search used [Kepler light curves from MAST](https://archive.stsci.edu/missions-and-data/kepler) for 742 stars with two or more entries classified as candidates or confirmed planets in the [NASA cumulative KOI table](https://exoplanetarchive.ipac.caltech.edu/docs/PurposeOfKOITable.html). It masked listed transit windows. The initial signal in KIC 10130039, also known as KOI-1909 and TIC 158394479, had a period of 3.14586008 days, midpoint 133.546031 BKJD and half-depth duration 0.591 hours. BKJD is barycentric Julian date in TDB minus 2,454,833. The [first timing file](results/k4/frozen/A.csv) and [SHA-256 digest](results/k4/frozen/A.sha256) were saved locally before the reserved quarters were fetched. They are not a public timestamp.

| Kepler observations | Usable windows | Corrected flux depth | Aperture flux depth |
|---|---:|---:|---:|
| Search, Q1–13 | 271 | 54 ± 7 ppm | 55 ± 7 ppm |
| Reserved, Q14–17 | 79 | 63 ± 13 ppm | 70 ± 13 ppm |
| All quarters | 350 | 56 ± 6 ppm | 58 ± 6 ppm |
| Half an orbit later | 348 in aperture flux | −7 ± 6 ppm | −8 ± 6 ppm |

Positive depth means dimming, in parts per million of the aperture brightness. Errors are formal 1σ estimates with a floor from the per-quarter noise. Aperture and corrected flux come from the same detector samples. At the original period, even and odd aperture depths are 55 ± 8 and 62 ± 8 ppm. Widening the windows excluded around the three known planets by 50% yields 58 ± 7 ppm. The [663 off-phase controls](results/k4/10130039_controls.csv) have a standard deviation of 5.64 ppm. The largest positive control was 2.39 times its own error. These overlapping shifts test the selected period only. They cannot measure the false-alarm rate for a blind search over many periods and stars. [All depth checks](results/k4/10130039_depths.csv)

### Timing and shape

Seventeen Kepler short-cadence files provide 126 usable windows in Q12–17. For the [joint fit](results/k4/models.csv) those measurements replace long cadence in those quarters to avoid double counting. A circular, limb-darkened model with finite exposures gives **3.14587191 ± 0.00000627 days** and a midpoint of **841.364751 ± 0.000956 BKJD**. The fitted duration from first to last contact is 40.9 minutes. The fitted instantaneous depth is about 71 ppm. Long exposures blur this very short event.

Assuming a single solar-radius host of 1.0123 solar masses, the fitted impact parameter is 0.978 and radius is about 1.16 Earth radii. The path lies close to the stellar limb. A different stellar radius, eccentricity, grazing configuration or host star can change the inferred size substantially. Formal errors condition on the model, timing and selected observations. [One-minute bins](results/k4/sc_binned.csv) · [Fit code](kfit.py)

### Where does the light disappear?

From 347 usable events in Kepler target pixels I measure 58.5 ± 5.8 ppm inside the pipeline aperture and 61.3 ± 6.6 ppm across the full downloaded stamp. The first moment of the missing light inside the aperture is 0.25 ± 0.41 arcsec east and 0.22 ± 0.54 arcsec south of the aperture light centroid. These are approximate uncertainties. Truncation, pointing and detector response can bias the centroid. The nearest separate [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) source in the query is 8.38 arcsec away. This favors a source near the target. A close unresolved companion remains possible. [Quarter groups and known transit checks](results/k4/location.csv) · [Gaia field](data/k4/gaia10130039.csv)

### Other observations

I tested the Kepler-only timing against all available usable TESS sectors for [TIC 158394479](https://exofop.ipac.caltech.edu/tess/target.php?id=158394479). Four two-minute sectors and eight MIT Quick-Look Pipeline sectors provided 72 windows. The Sector 81 full-frame cutout failed the image check. The fixed template gives 171 ± 214 ppm. Including timing uncertainty gives 246 ± 281 ppm. TESS lacks the precision to distinguish zero from the predicted shallow transit. [Measurements](results/k4/tess.csv)

Eleven Keck/HIRES velocities from [Weiss et al., table 2](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/270/8/table2) give a circular, fixed-phase semi-amplitude of 2.12 ± 3.61 m/s, or 0.80 ± 5.05 m/s when including the three known transit periods. These are unweighted fits with free signed amplitudes, a constant offset and residual-based errors. They provide no significant mass measurement. [Velocity fits](results/k4/velocity.csv)

### Competing explanations

I ran [TRICERATOPS](https://triceratops.readthedocs.io/en/latest/) 1.1.0 with one million draws per scenario, the Q3 aperture as a proxy, the binned Q12–17 one-minute data, a Gaia field population, TIC parameters and high-resolution imaging from [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=158394479). I used the 5σ WIYN 692 nm limits and the Palomar K-short curve with monotone conservative envelopes. The software uses approximations for the aperture and stellar populations. It estimates missing stellar parameters for two nearby sources. I did not apply a multiplicity boost or incorporate the velocities or measured pixel centroid as likelihoods.

| Explanation | Range of model weights across three seeds |
|---|---:|
| Planet on Kepler-334, with or without dilution | 34.4–39.7% |
| Planet on a bound companion | 44.4–49.7% |
| Planet on an unrelated or resolved star | 0.2–0.6% |
| Eclipsing binary scenarios combined | 14.0–15.7% |

The software counts a planet orbiting a different star as a false positive for the target. Its target false-positive probability is **60.3–65.6%**. That number is distinct from the eclipsing-binary weight. Removing the imaging limits gives 70.7%. Raising the assumed photometric error by 25% gives 62.3%. These are model comparisons conditioned on an astrophysical event. The software does not include every instrumental explanation. The result falls well short of statistical validation. [Scenario runs](results/k4/scenarios.csv) · [Implementation](ktri.py)

## Second lead in the Kepler-308 field

KIC 5289854 shows a weaker 4.11761578-day signal at 171.282222 BKJD with a 2.12-hour template. Corrected depths are 145 ± 25 ppm in 193 search windows and 161 ± 56 ppm in 43 reserved windows. The reserved result is only 2.86 times its error, among hundreds of predictions. The full aperture measurement is 154 ± 23 ppm. A separate pixel measurement gives 123 ± 20 ppm. Neither measurement is an independent new epoch. This lead remains exploratory. [Depth checks](results/k4/5289854_depths.csv) · [Controls](results/k4/5289854_controls.csv) · [Pixel tests](results/k4/5289854/location.csv)

## Search and novelty checks

I searched 0.38–55 days using the strongest box-shaped dips in five period bands in Q1–13. The search returned 7,453 initial peaks, including multiple aliases. After local baseline and timing fits, I saved 420 predictions for 135 stars in eight batches. All 420 have reserved-quarter measurements. These tests share data and include aliases. Of 29 stars with at least one reserved depth over 2.6 times its error, three passed exploratory screens for out-of-transit harmonics and half-phase eclipses. KIC 8552719 matches a known nearby [eclipsing binary](https://keplerebs.villanova.edu/) at KIC 8552540, with half its orbital period and similar timing. The other two are discussed above. Thresholds and checks were developed during exploration. [Targets](results/k4/targets.csv) · [Frozen timings](results/k4/frozen/) · [Vetting results](results/k4/screen.csv)

I did not find either surviving period assigned to its star in the [NASA Kepler KOI and threshold-crossing tables](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_Data_Products_Overview.html), including seven historical KOI and four TCE tables, the confirmed Kepler planet export or the [Kepler architecture catalog](https://kona.ubishops.ca/architecture/). Public searches by period and identifier also did not establish a prior report. Search indexing and supplemental material are incomplete. Catalog absence cannot establish priority.

The [audit](kaudit.py) verifies the saved hashes, split quarters and timings and reproduces the depths from the files. Five test trains injected into already detrended Kepler data were recovered in five period bands. These are code checks only. They do not establish completeness, reliability or sensitivity to long periods, timing variations or severe blending. [Replay log](results/k4/audit.log) · [Injection results](results/k4/injections.csv)
