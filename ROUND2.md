# TESS verification · 13 December 2026

**The LP 792-16 dip repeats. The strongest additional signal is the 13.375-day dip at TOI-5034.** Both have prior public reports. The search also recovered a 4.705-day dip in the TOI-5034 field and a 5.839-day dip in the HIP 8152 field. The data do not establish that any of these are new planets.

## What changed for LP 792-16

I went back to the [SPOC validation XML](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206190142-s0001-s0096-0000000437259912-01071_dvr.xml). The pipeline fit six events at 11.53774684 days. At that timing the [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) shows dips in all four sectors. Its Sector 100 data flag every in-transit sample for cycles 220 and 221. The first extraction used looser filtering. I excluded those two windows, leaving one clean Sector 100 event at **671 ± 203 ppm**, plus six earlier events. The combined fit moves the next predicted midpoint about eight minutes earlier.

The Sector 90 fast-cadence curve gives 694 ± 151 ppm. The Sector 9 TGLC point-spread-function extraction is an outlier, with two very different depths of about 7,842 and 122 ppm. The reductions share TESS observations. Each sector enters the joint fit only once. The 5.77-day alternative predicts intervening dips, which measure only 89 ± 87 ppm. The 11.54-day period is favored. The [November 1 Zenodo record](https://doi.org/10.5281/zenodo.23858324) already reports this candidate. The original radius estimate remains conditional on a planet crossing this particular star.

[Individual reductions](results/round2/alternate_events.csv) · [Quality-filtered timing](results/round2/437259912_timing.csv) · [Revised forecast](results/round2/437259912_predictions.csv)

## Repeating signals

Window counts use fixed input timings and the stricter local coverage requirement. The fitted depths and periods come from a separate joint trapezoid fit. A window means there were enough data to test for a dip. Individual windows can be consistent with zero. Errors are formal and omit correlated noise and selection effects. One part per million (ppm) is 0.0001%.

| Field | Fitted days | Depth in ppm | Duration | Windows | Main check |
|---|---:|---:|---:|---:|---|
| [LP 792-16](results/round2/437259912_timing.csv) | 11.537728 | 820 ± 91 | 1.98 h | 7 | Six SPOC windows and one extra QLP window |
| [TOI-5034](results/round2/306990399_timing.csv) | 13.375329 | 1,808 ± 125 | 3.79 h | 17 | All 17 depths positive, across nine sectors |
| [TOI-1630](results/round2/317597583_timing.csv) | 4.573823 | 159 ± 15 | 2.51 h | 53 | 13 later windows give 184 ± 29 ppm |
| [TOI-5395](results/round2/298070500_timing.csv) | 16.054191 | 370 ± 36 | 4.86 h | 10 | Three extra QLP windows give 364 ± 71 ppm |
| [TOI-5034](results/round2/306990399_repeat.csv) | 4.705173 | 1,062 ± 100 | 2.15 h | 41 | Aperture flux and corrected flux agree within their formal errors |
| [HIP 8152](results/round2/164767175_repeat.csv) | 5.839272 | 207 ± 24 | 3.31 h | 21 | The light curve repeats, but one sector shifts the apparent source |
| [TOI-6284](results/round2/286763141_repeat.csv) | 5.244542 | 331 ± 33 | 2.10 h | 26 | Remains after masking 3.448 and 7.349 days |

![Four TESS light curves](results/round2/profiles.png)

**TOI-5034 (TIC 306990399)** merits follow-up first. After masking the listed 8.704-day transits, the [archive timing](https://archive.stsci.edu/missions/tess/catalogs/tce/tess2018206190142-s0001-s0096_dvr-tcestats.csv) gives 1,846 ± 215 ppm in Sectors 66 and 93, and 1,685 ± 171 ppm in eight later windows from Sectors 100–103. Earlier QLP data from Sectors 12, 13 and 39 give 1,534 ± 262 ppm. Two Sector 39 windows line up. That does not account for every dip discussed by [RAVEN](https://arxiv.org/html/2603.22597v1). Odd and even depths differ by about two formal standard errors. The opposite phase measures −125 ± 182 ppm. A [December 6 preprint](https://doi.org/10.5281/zenodo.24891547) already reports the 13.375-day candidate. I did not reproduce its statistical validation.

The 4.705-day signal also appears in [public follow-up data](https://github.com/eumemic/exoplanets/blob/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public/followup_toi_hosts.csv). A coarse initial period extrapolated poorly to the early sectors. Using the public timing with both longer signals masked gives 1,187 ± 197 ppm there. This is a retrospective recovery. Both signals peak near the target in the pixel tests, though neighboring stars remain possible.

**TOI-1630 and TOI-5395** also appeared in public searches. [TOI-1630](https://github.com/eumemic/exoplanets/blob/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public/followup_tce.csv) has a neighbor 9.3 arcseconds away with a similar pixel score. TOI-5395 has a prior transit-model fit warning in the [public vetting files](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public). Its odd and even depths differ by about two formal standard errors. The coverage test at the refitted TOI-1630 timing admits one additional window, hence 54 in the fitted summary.

![Additional dips](results/round2/additional.png)

**HIP 8152 (TIC 164767175)** has listed planets at 10.751 and 19.605 days. With those transits masked, the 5.839-day timing gives 236 ± 27 ppm through Sector 97 and 177 ± 45 ppm in Sectors 107–108. Sector 108 by itself gives 216 ± 63 ppm in three windows. The earlier [public signal file](https://github.com/eumemic/exoplanets/blob/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public/all_signals_toi_hosts.csv.gz) already covers four sectors spanning about 2,905 days, consistent with inclusion of Sector 107. It also lists the TOI-6284 timing. The HIP 8152 pixel maximum is 22 arcseconds north, moving to 6 arcseconds east when Sector 3 is removed. The two known planets peak within 3 arcseconds of the target in the same test. The source of this third dip is uncertain. A [subsequent analysis](hip8152/) tests the location with correlated pixel noise, applies three high-resolution imaging constraints and fits 120 velocities.

## Search and rejection checks

- Added 792 two-minute SPOC light curves from 131 stars beyond the first 49. Of those, 129 had at least two usable windows. The [second selection](expand.py) used public threshold crossings, including other periods at known hosts. [Sky and period matches](results/round2/matches.csv) exposed close matches to TOI-4175 and TOI-2072. The TOI-261 timing remains ambiguous. I did not count it as an extra planet.
- Also searched the 180-star cache directly with a 0.65–8 day box search, masking catalog transits and up to four distinct archive timings per star. The search requires two usable sectors. It returned 914 trial peaks on 160 stars. The comparison sectors were used to optimize the period, so their scores are exploratory. The [retest](results/round2/retest.csv) checked 451 peaks with local baselines and retained deep negative samples. Eight distinct targets passed the initial alias, odd-even, opposite-phase, consistency and split tests in [repeat.py](repeat.py).
- The three cleanest residual signals were already in public search files. The five other peaks have elevated scatter at alternate phases. Several hit the five-hour duration bound or change appreciably with detrending. I have kept those in the [results](results/round2/repeat.csv) for inspection. A public search output can contain noise and rejected objects.
- Pixel tests fit local trends, pointing and background to difference images, then shift a tapered reference image on a two-arcsecond grid. The scores compare relative fits and have no calibrated positional errors. The grid step does not imply two-arcsecond resolving power. [Sector sensitivity](results/round2/location_checks.csv) · [Aperture, alternate trend and sector omission tests](results/round2/confirm.csv)
- This extension focused on TESS. The earlier outer Solar System test recovered Sedna. No new moving object was established. No external submission was made.

## Observing windows

Approximate geocentric UTC midpoints after December 13, 2026. Forecasts assume constant periods. The formal errors omit timing variations. Visibility depends on the observing site. For source identification, the best test is simultaneous, spatially resolved photometry of the target and its neighbors, starting at least an hour before ingress and ending at least an hour after egress.

| Target and period | UTC midpoint | Formal error |
|---|---|---:|
| [HIP 8152 · 5.839 d](results/round2/164767175_repeat_predictions.csv) | Dec 14 at 03:24 | 7 min |
| [TOI-5034 · 4.705 d](results/round2/306990399_repeat_predictions.csv) | Dec 15 at 20:30 | 4 min |
| [TOI-1630 · 4.574 d](results/round2/317597583_predictions.csv) | Dec 16 at 08:06 | 8 min |
| [TOI-5395 · 16.054 d](results/round2/298070500_predictions.csv) | Dec 17 at 08:56 | 20 min |
| [LP 792-16 · 11.538 d](results/round2/437259912_predictions.csv) | Dec 24 at 13:17 | 5 min |
| [TOI-5034 · 13.375 d](results/round2/306990399_predictions.csv) | Dec 25 at 17:18 | 5 min |

## Noise checks and reproducibility

[Random phase tests](results/round2/noise.csv) compare the measured depth divided by its formal uncertainty with 20,000 combinations of independently shifted sectors per signal. Each sector draws from up to 150 usable comparison times at the same period. No combination equaled or exceeded the observed ratio for the seven rows in the table. The five weaker residuals had noise widths of 2.2–5.6 in the same units, versus 1.1–1.3 for those seven. Even some noisy signals beat every comparison. These draws reuse data, condition on selected periods and do not repeat the discovery search. They cannot provide a planet probability or an overall false-alarm rate.

The [input manifest](results/round2/inputs.sha256) covers the local data snapshot. The [original timing comparison](results/round2/validation.log) separates SPOC, overlapping QLP, extra QLP and aperture measurements. In the timing CSV files, combine only the original, outside and QLP extra rows to avoid counting exposures twice. The [refits](results/round2/fits.csv) use BTJD, equal to BJD TDB minus 2,457,000 days. The repeat search uses a separate [table](results/round2/repeat.csv). The lowercase period column is the input, and P is the refit. Run from the project root with the cached data.

```sh
source .venv/bin/activate
python verify.py
python verify_round2.py
```

To recompute from the selected inputs, run the following in order. The [selection script](expand.py) and [product IDs](results/round2/products.txt) document the 131-star expansion. The public comparison data came from [this repository snapshot](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public).

```sh
source .venv/bin/activate
for stage in survey crossmatch alternate_check validation centers profiles residual retest repeat confirm local_controls phase_noise verify_round2
do
  python "$stage.py" || break
done
```
