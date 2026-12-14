# Kepler-1618 follow-up · 14 December 2026 UTC

**Both additional periods remain candidates.** The timing predictions repeat unusually well on this star. The velocity data strongly disfavor an ordinary star eclipsing the bright target at either period. An unresolved host, a blend or correlated variability could still explain the measurements. See the [original Kepler analysis](KEPLER1618.md) for the selection, frozen ephemerides and model assumptions.

## How often can two predictions repeat by chance?

I retrieved Q14–17 for the 180 stars with 490 frozen predictions in batches 1–8. For each pair on a star, I discarded it if more than 10% of predicted events at the longer period overlapped the shorter signal during BKJD 131–1592. This uses the frozen durations, ignoring observing gaps. It reduces alias duplication. There were 122 eligible pairs on 34 stars, of which 82 pairs on 28 stars had no prior match for either prediction in the original screen.

The [repetition test](kpairnull.py) reproduces the target's two strongest reserved scores of 2.942 and 3.118. Each pair receives the weaker score. For each control, I shifted all predictions on each star by the same random offset within ±200 days, independently across stars. A second test resampled those offsets separately by quarter. I compared the target with the highest pair score anywhere in each control search.

Variability makes large raw scores common on some stars. I also ranked each individual prediction against its own shifted scores, then took the weaker rank. Ties count against the candidate. Results for the 82 pairs with no prior match follow.

| Statistic | One offset per star, 4,096 trials | Separate offsets by quarter, 20,000 trials |
|---|---:|---:|
| Raw score, target only | 0 | 1 |
| Raw score, any eligible star | 3,859 | 15,697 |
| Rank, target only | 9 | 3 |
| Rank, any eligible star | 113 (2.76%) | 287 (1.44%) |

Including previously matched periods gives 172/4,096 and 401/20,000 for the ranked search. These comparisons are conditional on the saved predictions. The statistic and overlap rule were chosen after seeing the target. Shifts reuse data, can encounter real signals and cannot reproduce every instrumental artifact. This exercise does not calibrate the complete discovery pipeline or give a probability that a candidate is a planet.

## Can a stellar eclipse explain the dip?

The [companion analysis](kcompanion.py) uses 16 unflagged [APOGEE DR17 visits](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=III/286/allvis) of 2M19404209+4555512. I fitted a constant systemic velocity and inflated quoted errors by 1.80 to account for excess scatter. The model assumes an edge-on orbit, a 1.41 solar mass star, the 1.65 solar radius timing solution and velocities tracing the primary. It checks both signs at conjunction for each period and twice each period. I scanned eccentricities 0–0.90 by 0.01 and argument of periastron in one-degree steps.

For a 0.08 solar mass companion, **all 131,040 grid points** worsened chi-square by at least 200 relative to the constant model, even after refitting its offset. For smaller companions I solved for the largest mass anywhere on the sampled grid with a chi-square increase of at most 25. This is a screening threshold. The values below are conditional ceilings in Jupiter masses, with no measured planetary mass or calibrated confidence level.

| Maximum eccentricity | 11.159 d | Twice 11.159 d | 18.617 d | Twice 18.617 d |
|---|---:|---:|---:|---:|
| 0 | 4.47 | 7.85 | 5.83 | 8.06 |
| 0.60 | 6.13 | 8.36 | 8.13 | 10.55 |
| 0.90 | 11.90 | 19.71 | 32.98 | 18.29 |

Timing errors, spectra dominated by another star and orbits outside the grid limit this inference. A separate eclipsing system can leave the primary velocity almost unchanged.

## How close could another host be?

I refitted 683 along-scan measurements from [Gaia DR4](https://www.cosmos.esa.int/web/gaia/dr4) for source 2080067440445173760, recovering 0.8012 milliarcseconds parallax versus the catalog's 0.8017. The orbit test averages these into 78 visits with an assumed 0.05 milliarcsecond uncertainty floor per visit. It refits sky position, proper motion, parallax and the APOGEE velocity offset after subtracting each trial orbit.

At every mass ratio and orbital size the script tests 4,096 random orientations and phases for each of two eccentricities. It assumes a light ratio equal to the fourth power of the mass ratio. The velocity model brackets two scenarios, tracing either the primary or the light-weighted center. The latter gives these fractions exceeding a joint chi-square increase of 25 at a mass ratio of 0.7.

| Relative semimajor axis | Circular | Eccentricity 0.6 |
|---|---:|---:|
| 10 AU | 100% | 98.8% |
| 15 AU | 99.4% | 45.5% |
| 30 AU | 0% | 12.9% |
| 60 AU | 0% | 0% |

These are fractions of simulated geometries. They do not specify the prevalence of real companions. Near-equal stars can also hide their motion in the combined light. At this distance 30–60 AU subtends about 0.024–0.048 arcseconds at full projection. The [archived Robo-AO entry](https://web.archive.org/web/20180831160916id_/http://roboaokepler.org/koi_pages/KOI-4640.html) reports no detected star within 4 arcseconds, but its target-specific sensitivity plot was unavailable. The host remains uncertain.

## Independent observations

The longer signal's expected peak depth is about 71 ppm. The earlier eight-sector TESS fit gave +564 ± 420 ppm. A single usable Gaia G visit in the predicted window gave +75 ± 1,164 ppm in a fixed-window fit. Neither distinguishes the dip from zero. A new observation needs a depth uncertainty around 14 ppm or better for a nominal five-error test with known timing. Timing uncertainty and correlated noise demand better precision.

## Reproduce the two new tests

From the repository root with Python 3.12, run the following. The public downloads stay under ignored directories. The first command installs the numerical dependencies plus PyArrow.

```sh
python -m pip install -r requirements-followup.txt
python -m unittest -v test_followup
python kcatalog.py
KEPLER_SAMPLE=single python kpairnull.py --fetch
python kcompanion.py --fetch
```

The pair test only downloads reserved quarters for stars with multiple predictions. The full 180-star retrieval also covered single predictions. For repeat runs with complete caches, omit both fetch flags and skip the catalog step. Live catalogs and archive availability can change. The Gaia reader checks the layout of the DR4 Golden Sample file and downloads only the relevant row group and footer.

**Data credits.** Kepler via NASA/STScI MAST, NASA Exoplanet Archive, Kepler architecture catalog, SDSS-IV APOGEE via CDS/VizieR, and ESA/Gaia/DPAC. This work has made use of data from the European Space Agency (ESA) mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium ([DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium)). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement. See Gaia Collaboration et al. (2016, 2026) and [Gaia DR4 credits](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/).
