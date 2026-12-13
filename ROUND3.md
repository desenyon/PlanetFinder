# TESS search with reserved observations

**13 December 2026 · No original planet discovery established.** The strongest result is a timing correction in the TOI-2457 field (TIC 117799904). Two candidate transit times almost coincide in a Sector 109 exposure sequence. Counting that window toward the shorter signal substantially overstates its depth. Both candidate periods have prior public records. I could not establish priority for the timing correction.

![The overlapping window and a separate test of the shorter period](results/r3/overlap.png)

## TOI-2457.01 may transit about 15 hours earlier than expected

[ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=117799904) lists a period of 14.199354 ± 0.004007 days from two Sector 32 events. That uncertainty accumulates over six years. Two additional dips in [TESSCut](https://mast.stsci.edu/tesscut/) Sector 110 fall close to BTJD 4347.13 and 4361.32. They appear in all four tested apertures. Their combined depth varies from 1,688 to 1,928 ppm, where ppm means parts per million of stellar flux.

Fitting the first Sector 32 event and those two Sector 110 events gives **14.1952585 ± 0.0000311 days**, an epoch of **2175.25248 ± 0.00355 BTJD**, and a duration of **2.72 ± 0.14 hours**. BTJD is BJD TDB minus 2,457,000 days. This fit assumes 154 cycles between the first and last dips. I excluded two events that could contain both signals. The fit predicts both excluded windows, including the October 5, 2026 dip in Sector 109. The two predicted midpoints there are 14.4 minutes apart. I noticed that event before revising the period, so this test is retrospective. The change is about one original period uncertainty. The formal fit errors do not include alternative cycle counts or transit timing variations.

The next estimated midpoint for the longer signal is **December 15, 2026 at 04:59 UTC** (December 14 at 8:59 p.m. PST), with roughly five minutes of formal error. This is a geocentric prediction. Local visibility has not been established. [Forecast](results/r3/outer_predictions.csv) · [Coverage by cycle](results/r3/2457_outer_coverage.csv) · [Aperture comparison](results/r3/apertures2457.csv)

## What remains of the 3.291-day signal

The latest two-minute sector was reserved during the search. My initial prediction gave a 777 ± 116 ppm dip in Sector 109. I subsequently found an [October 11 preregistration](https://doi.org/10.5281/zenodo.23297281) covering this signal. For comparison I used its published timing of 3.2911037 days, epoch 4015.96501 BTJD and 1.94-hour duration. At those times the same sector gives 779 ± 113 ppm before correcting for overlap. The first window alone gives 2,604 ± 265 ppm.

The table excludes observations within 3.5 hours of the revised longer-period events. It also excludes extreme outliers and, in Sector 110, three adjacent samples on each side of each extreme outlier. I added this cut after seeing large instrumental excursions in the full-frame extraction. All errors below are formal. The final column is the standard deviation of depths from 200 timing shifts at the same period.

| Observations | Usable windows | Dip depth (ppm) | Shifted scatter (ppm) |
|---|---:|---:|---:|
| Sectors 32, 98, 106 | 23 | 504 ± 54 | 62 |
| Sector 109 | 5 | 371 ± 126 | 102 |
| Sector 110 | 5 | 319 ± 136 | 134 |
| Sectors 109 and 110 | 10 | 347 ± 92 | 86 |
| All five sectors | 33 | 464 ± 47 | 53 |

Sector 110 used an 11 × 11 full-frame cutout. The [MAST](https://archive.stsci.edu/missions-and-data/tess/) two-minute search for this star ended at Sector 109. The Sector 5 cutout had no usable stellar image. The external preregistration specifies two-minute light curves and particular analysis rules. This independent check cannot determine its formal outcome. The [uncorrected extraction](results/r3/2457_check.csv) has severe outliers and should not be used for inference.

After excluding the longer-period transits, the shorter signal gives 523 ± 66 and 404 ± 66 ppm in alternating cycles and 50 ± 43 ppm at the opposite phase. Its [coarse difference-image peak](results/r3/117799904_separate-pixels.csv) is 4 arcseconds east and 4 south of the target. The [Gaia DR3 cone search](data/r3/gaia2457.csv) via [VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) shows neighbors at 17.2 and 23.7 arcseconds, and the target has RUWE 1.55. TESS pixels cannot exclude a blended stellar eclipse or an unresolved companion. Spatially resolved photometry during separate predicted windows is needed to localize the dimming.

[Per-window measurements](results/r3/2457_clean.csv) · [Corrected summary](results/r3/2457_corrected.csv) · [Timing analysis](separate3.py)

## Search coverage and rejection checks

I selected 426 additional stars with known small planets or candidates from the [ExoFOP export](data/exofop.csv), favoring bright stars and systems with multiple signals. The latest two-minute sector was reserved for each star. The 2,300 training light curves exclude one Sector 70 product for TIC 218354669 that returned HTTP 404 at both archive locations. The [original plan](results/r3/planned.csv) and [actual plan](results/r3/plan.csv) preserve the difference. For heavily observed stars I used up to eight training sectors.

I masked catalogued transit windows and scanned periods of 0.235–22 days. I measured 9,835 peaks on the original cadence after filtering. The search checked consistency across sectors, alternating depths, opposite-phase dips, dependence on one event and known period multiples. I compared periods to NASA, ExoFOP, RAVEN and [public search outputs](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public). A missing entry does not establish novelty.

Across seven batches I saved and hashed 139 predictions for 84 stars before fetching their reserved observations. Of those, 134 had usable coverage. The other five could not be tested. The hashes check that the saved predictions and test tables agree, without proving external priority. The search was exploratory and its thresholds were not externally preregistered. Searches over many periods produce false positives. The timing shifts are diagnostics, not a global false-alarm probability.

- **TOI-5392, 1.106118 days.** The combined two-minute depth was 36 ± 5 ppm. Five extra MIT QLP sectors produced [107 additional windows](results/r3/5392_extra.csv) with 3 ± 7 ppm at fixed timing. A nearby Gaia star is another source of ambiguity.
- **GJ 806, 1.632 and 1.838 days.** Both fits weaken after removing a sinusoid near 0.204 days. TOI-771's 1.395-day peak also has a strong 0.465-day harmonic. [Sinusoid checks](results/r3/periodic.csv)
- **HD 260655, 9.308 days.** A 5.10-hour fitted duration is more than twice the estimated 2.32-hour circular central duration. Alternate phases show large excursions, and the reserved signal falls to 1.55 formal standard errors with shorter detrending. TOI-4443's 8.001-day signal has only two usable reserved windows and weak raw-aperture support.
- **Other repeated signals.** TOI-4647 at 3.293 days has a [December 9 report](https://doi.org/10.5281/zenodo.25017640). TOI-6078 at 6.298 days has a [prior offset warning](https://github.com/eumemic/exoplanets/blob/e2eee928fd621f75c1621f6b4206d34bb222ae59/results_public/followup_toi_hosts.csv) and only one usable reserved event. The other strong reserved peaks near 3.442 and 3.154 days were also in public search files.

A [synthetic test](results/r3/injections.csv) recovered four of five deliberately added signals as the highest peak in their period ranges. The 16.552-day signal, sampled only three times, ranked behind an 11.102-day alias. These five tests check the implementation and cannot estimate search completeness. This pass covered TESS photometry only. No external submission or publication was made.

## Audit and rerun

[All predictions and tests](results/r3/all_tests.csv) · [Phase comparisons](results/r3/offphase.csv) · [Detrending and aperture checks](results/r3/controls.csv) · [Input hashes](results/r3/inputs.sha256)

The [native folding code](fold3.cpp) uses short time segments and a fine phase grid. The [selection and fit](verify3.py) operate on training sectors. To check the cached results from the project root, run the commands below. Frozen results can be checked without recompiling the search code.

```sh
source .venv/bin/activate
python verify.py
python verify_round2.py
python audit3.py
python separate3.py
python figure3.py
```

To rebuild the native search on Apple Silicon, use the following commands. Existing peak files are skipped.

```sh
clang++ -std=c++17 -O3 -ffast-math -march=native -dynamiclib fold3.cpp -o results/r3/fast.dylib
python hunt3.py 426
python assess3.py
python recovery3.py
```
