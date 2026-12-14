# Kepler-1618 · Unsaturated Gaia images and additional photometry

**14 December 2026 UTC. Neither candidate is validated.** Eight Gaia detector images show an unsaturated core. Repeated scans constrain some possible blends. The independent TESS data lack the precision to test a 70.5 ppm dip. Reprocessing Kepler adds useful measurements but shares the original observations and some of their noise.

## Which images preserve the stellar core?

Gaia DR4 source 2080067440445173760 has one full two-dimensional crossing in the [epoch images](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html), transit 65531625672160445 on 25 January 2017. AF2–9 give eight ungated 18 × 12 windows, with approximately 59 × 177 milliarcsecond sampling. Both CCD flag words are zero for each detector, including the saturation rejection bit and masked saturation count. Peak samples span 28,253 to 33,122 electrons. A separate check of the epoch photometry found no AF2–9 saturation correction. None of this crossing's along-scan observations entered the Gaia astrometric solution. The images have highly unequal sampling in the two directions. They do not substitute for equally sharp imaging at every angle.

For each detector [windows.py](windows.py) subtracts the background and measures the autocorrelation divided by its zero-lag value. It combines the eight detectors by the median. It searches lags from 150 to 750 milliarcseconds for an excess above the comparison median, scaled by the median absolute deviation. The target scored 1.09. Of 49 comparison stars, 38 scored at least as high when evaluated against the remaining stars. The maximum comparison score was 5.96. A synthetic companion one magnitude fainter at 0.5″ exceeded that threshold in 70/72 directions. At 0.3″ even equal brightness failed to give 95% recovery.

I checked the two [Roman](README.md) raw ramps again. WFI02 has 65,535 counts in the first central read and all four later groups. A WFI11 central pixel went from 63,386 to only 63,440 counts in the next group. Both calibrated cores have saturation flags. A [Las Cumbres frame](https://archive-api.lco.global/frames/63365408/) on 22 August 2023 is unsaturated but has a reported 1.64″ image width. Its midpoint was 93.5 and 127.1 hours after the nearest predicted shorter and longer events.

## A check between 0.175 and 0.75 arcseconds

[projected.py](projected.py) tests the 573 clean one-dimensional AF2–9 windows from 78 visits. At each trial separation and direction it projects a companion onto the scan, then compares the normalized brightness there with the opposite side. It requires both locations inside the readout, at least 2.75 samples from the center, at least four detectors per visit and eight usable visits. The statistic is the median of the per-visit means. The threshold at each separation is the largest absolute statistic over all angles among the [202 comparison stars](sample_test.py). The target stays below all 13 thresholds.

| Separation | Faintest tested contrast reaching 95% | Directions above threshold |
|---|---:|---:|
| 0.175″ | None in the 2.5–7.0 mag grid | — |
| 0.200″ | 2.7 mag | 70/72 |
| 0.250″ | 3.5 mag | 72/72 |
| 0.300″ | 4.5 mag | 71/72 |
| 0.400″ | 5.0 mag | 69/72 |
| 0.450″ | 5.3 mag | 70/72 |
| 0.500″ | 4.6 mag | 72/72 |
| 0.600″ | 4.7 mag | 72/72 |
| 0.750″ | 3.9 mag | 72/72 |

For the injection test I shifted copies of the observed samples, kept the primary fixed and evaluated recovery at the injected angle. It assumes identical profiles, linear interpolation and a fixed window. It omits new shot noise, centroid movement, changing cross-scan throughput and onboard source selection. These sensitivities are conditional. The 2D and projected tests use different observations from the same mission.

**Real pairs provide an important check.** For catalog pairs 0.15–0.75″ apart with the brighter source in the scan table, I used the nearest tested radius and searched all angles. Of 20 pairs, 17 exceeded the threshold, all within 25° of the catalog direction. One successful pair had 4.74 magnitudes of contrast at 0.441″. Misses included 0.49 mag at 0.167″, 2.48 mag at 0.654″ and 5.72 mag at 0.715″. This small Gaia-selected sample does not establish completeness. Even a fully eclipsed star about 10.4 magnitudes fainter in the Kepler band could mimic a 70 ppm dip. Gaia G and Kepler magnitudes differ.

## What the extra Kepler light shows

[extra_flux.py](extra_flux.py) uses the [frozen periods and windows](../results/k5/frozen/single4.csv) with the same known-planet control as [reserved.py](reserved.py). Positive values mean dimming in ppm. The two columns overlap and must not be combined.

| Signal | Extra samples only | Extra samples plus reserved aperture | Range omitting one quarter from expanded fit |
|---|---:|---:|---:|
| Kepler-1618 b | 26.8 ± 17.5 | 50.1 ± 16.3 | 33.7–54.6 |
| 11.159 days | 34.9 ± 21.6 | 36.6 ± 13.3 | 32.3–43.6 |
| 18.617 days | 29.6 ± 31.8 | 41.4 ± 18.4 | 30.7–53.6 |

- The first channel uses pixels outside the optimal aperture in all 17 quarters, with covariance weights from differences of neighboring four-hour averages. It assumes the target dims in proportion to the median wing image. Other stars in those pixels can dilute the signal.
- The second channel includes 4,636 nonzero-quality cadences passing the [Lightkurve default mask](https://github.com/lightkurve/lightkurve/blob/main/src/lightkurve/utils.py) and an impulse filter. The original search required zero flags. In this channel, clean aperture samples can constrain the local baseline outside the dip. The expanded fit replaces this channel in Q14–17 with the full usable aperture there, counting each cadence in that aperture only once.
- The aperture fit uses a Matérn 3/2 covariance estimated off transit. Errors take the largest of the formal error, event scatter, quarter scatter and dispersion over 401 shifted clocks. The latter overlap and test specific periods. None of the shifts exceeded either expanded signal's nominal score. That comparison cannot supply a survey false-alarm probability.
- This is an exploratory reanalysis. An earlier extraction with unfiltered linear baselines and different pixel weights gave expanded estimates of 18.8 ± 26.7 and 46.7 ± 25.4 ppm before adding the quarter scatter check. The final estimates depend on outlier rejection and the noise model. The quarter check reduced the expanded known-planet score from 5.29 to 3.08. The [previous analysis](README.md) used a different estimator. All these Kepler checks reuse epochs, stellar variability and processing.

## Can faster TESS sampling supply 14 ppm?

[tess_fast.py](tess_fast.py) uses MIT QLP sectors 14, 15, 40 and 41 and 20-second SPOC light curves for sectors 74, 75, 81 and 82, replacing the overlapping two-minute products. The [Kepler fits](../results/k5/9412623/fits.csv) at 1.65 solar radii set the template shapes and clocks. Errors include sector clustering and shifted predictions. Results were −130 ± 402 ppm for the known planet, −895 ± 498 for the shorter signal and **+127 ± 490 ppm** for the longer one. This reduction provides no independent detection.

The highest full-star count rate estimated from median aperture flux times CROWDSAP divided by FLFRCSAP was about 850 electrons per second. For the longer period, summing cadence duration times the squared unit-peak template gives 44.44 equivalent hours. Applying the highest rate throughout and assuming only target photon noise gives 85.8 ppm. That is already six times the 14.1 ppm target for a five-standard-error detection at the fixed time. The shorter peak of 54.6 ppm requires about 10.9 ppm. Better precision alone could establish a repeat dip while still leaving its source uncertain.

## Reproduction

Start with the [imaging environment and caches](README.md#reproduce-the-image-and-reserved-quarter-tests) and run from the repository root. The fetch fills in the regional catalog for the real-pair check. The additional Kepler and TESS files are stored in the ignored data directory.

```sh
export OPENBLAS_NUM_THREADS=1
(cd data/imaging && PYTHONPATH=../.. python -m imaging.fetch)
KEPLER_SAMPLE=single python -c 'import kgather, kaux; assert kgather.download(9412623); kaux.tpf(9412623)'
python -m imaging.windows
python -m imaging.projected
python -m imaging.extra_flux
python -m imaging.tess_fast
python -m imaging.verify_extra
```

The verification checks the extra-channel fits against synthetic dips, sign and interpolation of the projected companions, catalog-pair recovery and the reported measurements. The Roman raw ramps and Las Cumbres frame are separate archive checks.

**Credits.** ESA/Gaia/DPAC, [DR4 acknowledgments](README.md#reproduce-the-image-and-reserved-quarter-tests), NASA Kepler, NASA TESS, MAST, MIT Quick-Look Pipeline, NASA Ames SPOC, Roman WFI program 1087 and Las Cumbres Observatory global telescope network.
