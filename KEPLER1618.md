# Two additional transit signals near Kepler-1618

**13 December 2026 · KIC 9412623 · TIC 271546110 · KOI-4640 · Unconfirmed**

I found two sets of shallow dips at **11.159 days** and **18.617 days** in the Kepler aperture containing [Kepler-1618 b](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1618). The known planet orbits every 6.108 days. The two additional signals survive removal of overlapping events and a separate extraction of the detector pixels. I found no prior report of the two periods belonging to this star in the sources checked. Their planetary nature, host and originality remain unverified. The period labels below are descriptive, not formal planet designations.

![The known planet and two proposed signals in re-extracted Kepler flux](results/k5/9412623/kepler1618.png)

## What was predicted before the test

The search selected 1,230 Kepler stars with one qualifying entry in NASA's cumulative KOI table. It included candidates and confirmed planets with periods between 0.45 and 45 days, listed planet radii below 4.5 Earth radii, stellar radii below 1.4 solar radii and catalog signal-to-noise of at least 10. Stellar radii in other catalogs can differ substantially. The [input list](results/k5/targets.csv) uses the KOI values. The search masked listed transits, searched 0.38–55 days and used Q1–13 to predict additional dips. I recorded [batch four](results/k5/frozen/single4.csv) and its [local checksum](results/k5/frozen/single4.sha256) before downloading the associated Q14–17 observations. Six trial timings for this star entered that batch, including aliases.

| Prediction | Shorter signal | Longer signal |
|---|---:|---:|
| Frozen period, days | 11.15866394 | 18.61668253 |
| Frozen midpoint, BKJD | 141.669501 | 146.133005 |
| Box width at half depth, hours | 5.01 | 4.33 |
| Q1–13 corrected depth | 66 ± 8 ppm, 81 windows | 79 ± 10 ppm, 48 windows |
| Q14–17 corrected depth | 38 ± 13 ppm, 20 windows | 51 ± 16 ppm, 14 windows |
| All corrected flux | 60 ± 7 ppm | 73 ± 8 ppm |
| Half an orbit later | 4 ± 7 ppm | 7 ± 11 ppm |

Time is BJD TDB minus 2,454,833. Depth is measured in parts per million of the aperture brightness. Quoted errors here are formal 1σ estimates using the larger of the white-noise floor and event scatter estimate. Both signals are shallower in the reserved corrected flux. The individual test scores of 2.94 and 3.12 are modest given the search size. The combined statistics reuse the discovery observations. [Full test results](results/k5/hold-single4.csv) · [Shorter signal checks](results/k5/9412623_11.15866_depths.csv) · [Longer signal checks](results/k5/9412623_18.61668_depths.csv)

## Direct checks on the observations

The closest approach between the two predicted series is over 18 hours during the observed baseline. To guard against counting the known planet's transits or the same data twice, I re-extracted events from uncorrected aperture flux without the original smoothing. I discarded events near another predicted transit, subtracted local baselines and grouped the errors by event.

| Measurement | Known 6.108 d | 11.159 d | 18.617 d |
|---|---:|---:|---:|
| Linear baseline | 55 ± 7 ppm | 54 ± 11 ppm | 72 ± 11 ppm |
| Quadratic baseline | 53 ± 7 ppm | 66 ± 9 ppm | 84 ± 12 ppm |
| Linear baseline, reserved only | 62 ± 15 ppm | 47 ± 20 ppm | 70 ± 16 ppm |
| Optimal aperture, re-extracted pixels | 55 ± 6 ppm | 64 ± 8 ppm | 75 ± 10 ppm |

Each extraction uses the same photons. Changes in the baseline model have a noticeable effect on both signals. No one estimate should be treated as exact. [Direct depths](results/k5/9412623/direct.csv) · [Pixel measurements](results/k5/9412623/location.csv)

The nearest separate source in [Gaia DR3](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) is 5.46 arcseconds west. A Q3 aperture approximation assigns it 0.64% of the total light. A roughly 1% eclipse on that neighbor could mimic the depth. I shifted each quarter's measured stellar image to that neighbor's location and integrated it through the original aperture. That simple model predicts a missing-light centroid 2.6–3.1 arcseconds west. I measured **0.27 ± 0.49 arcseconds east** and **0.23 ± 0.42 arcseconds east**, respectively. This disfavors that star. The shifted-image model is approximate and the pixel scale is about 4 arcseconds. The test cannot exclude a closer unresolved companion. [Gaia field](data/k4/gaia9412623.csv) · [Neighbor model](results/k5/9412623/neighbor.csv)

## Fitted periods and limits

Using a circular, limb-darkened model integrated across each long exposure, with assumed stellar mass 1.41 solar masses and radius 1.65 solar radii, gives these [joint-data estimates](results/k5/9412623/fits.csv). Both were fitted after the reserved test.

| Quantity | Shorter signal | Longer signal |
|---|---:|---:|
| Period, days | 11.15896 ± 0.00019 | 18.61728 ± 0.00028 |
| Midpoint, BKJD | 855.8367 ± 0.0068 | 872.1928 ± 0.0064 |
| First to last contact | 5.91 hours | 5.63 hours |
| Conditional radius | 1.23 Earth radii | 1.45 Earth radii |

The unblended radii depend on which star dimmed. Using the KOI stellar parameters instead gives about 0.99 and 1.10 Earth radii. The period ratio of about 1.6684 is near 5:3. Timing errors in six blocks were roughly 18–22 minutes. I found no clear anticorrelation between the two signals and no dynamical mass measurement. Four [TESS](https://archive.stsci.edu/missions-and-data/tess/) sectors with two-minute data contributed seven and five usable windows. The respective depths of −180 ± 384 and 570 ± 644 ppm cannot meaningfully test the predicted depths. [Timing checks](results/k5/9412623/timing.csv) · [TESS comparison](results/k5/9412623/tess.csv)

## How often did false signals survive?

I reran the 10–25-day search on this star 1,000 times, with 500 independent quarter time offsets and 500 circular shifts of each quarter's flux. Both procedures preserve much of the variability within each quarter while breaking coherence across quarters. Three trials produced one signal with a reserved score above 2.6. None produced two. The same code returned both periods on the unmodified data. This is a conditional check on a selected star and period band. Zero successes in 1,000 trials is not a survey-wide false-alarm probability. [Randomized search results](results/k5/9412623/randomized.csv)

I also inverted the flux of the first 902 available stars and repeated the training search in the same band. Eleven regular and ten inverted curves showed pairs exceeding post hoc scores of 8.55 and 7.95. After tests for opposite-phase eclipses and out-of-transit harmonics, only the Kepler-1618 pair survived in that subset. The cutoffs were chosen after inspecting the pair. They cannot be used to claim a calibrated discovery significance.

### Astrophysical alternatives

Three [TRICERATOPS](https://triceratops.readthedocs.io/en/latest/) runs of one million draws per scenario gave the following [model weights](results/k5/9412623/validation.csv) using the same procedure for the known planet. Inputs include the Q3 pixel aperture, TIC stellar properties, a Gaia field sample and 30-minute bins of locally detrended aperture flux. I used no extra multiplicity factor or imaging contrast curve. The [ExoFOP record](https://exofop.ipac.caltech.edu/tess/target.php?id=271546110) lists a Robo-AO observation but no full sensitivity curve in the files I found.

| Signal | Probability assigned to alternatives to a planet on the target | Eclipsing binaries alone |
|---|---:|---:|
| Known planet | 6.84–6.98% | 0.093–0.103% |
| 11.159 days | 1.68–1.75% | 0.016–0.017% |
| 18.617 days | 4.98–5.41% | 0.048–0.060% |

These are conditional model comparisons, not measured discovery probabilities. Most alternative weight goes to planets on other stars. The simulations omit instrumental false alarms, depend on assumed priors, and do not prove a signal is planetary. Even the known planet has substantial alternative weight with this treatment. Applying an arbitrary multiplicity correction would overstate the evidence.

## Priority search

The [NASA Kepler tables](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_Data_Products_Overview.html), [Kepler architecture catalog](https://kona.ubishops.ca/architecture/), [ExoFOP record](https://exofop.ipac.caltech.edu/tess/target.php?id=271546110) and the [Villanova eclipsing-binary catalog](https://keplerebs.villanova.edu/) gave no match for either additional period on this star. A two-arcsecond [VizieR search](data/k4/9412623/vizier_planets.tsv) returned rows from 43 tables, including records of the 6.108-day planet. I did not identify the two proposed periods there, in public web searches or in the [Zenodo](data/k4/9412623/zenodo.json) and [DataCite](data/k4/9412623/datacite.json) metadata searches. Some literature searches returned unrelated historical references to Johannes Kepler. No search covered every unindexed table, preprint or private observation.

**Current disposition** — two promising transit candidates requiring independent vetting. No discovery announcement, submission or official designation has been made.
