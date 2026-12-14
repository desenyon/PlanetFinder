# How we choose the next observation

HIP 8152 d is the first target. The goal is a planet established by independent observations. An archive search can recover a previously reported signal without making it a new discovery. We track those claims separately.

## Order of work

1. **Verify the tools and inputs.** Start with the [public inventory](analysis/inventory.py). Compare observation IDs against the last verified snapshot. Keep failed requests visible, check the time standard and target for each product, and count each exposure once. Test the numerical tools against known solutions before measuring the target. Use anonymous public access and keep the downloads local.
2. **Look for a decisive measurement.** New light curves covering the predicted windows with a resolvable host or precise new velocities take precedence. Test the frozen period, phase and width before trying alternatives. A light curve with zero usable overlap supplies no depth constraint. A spectrum with an unconstrained zero point and no second visit supplies no orbital amplitude.
3. **Forecast the power of each remaining test.** Use actual sampling and measured noise. Where feasible, evaluate injected signals before interpreting target values. Compare against matched nulls, known planets and competing orbits. High-resolution imaging and spectroscopy can rule out specific blends but cannot substitute for observing an orbit.
4. **Prefer independent measurements over further reductions.** When direct coverage stalls, test for gravitational perturbations and match existing photometric predictions to independent velocity archives. Budget the number of hypotheses before looking for a large velocity peak. Test promising signals in a separate instrument or reserved epochs, audit their host and novelty, then revisit the list.
5. **Publish a checkpoint.** Save the input references, test definitions, negative results and small derived tables. Verify a replay and GitHub main before moving to the best remaining lead.

## Decision table at the start of cycle 20

The [planning estimates](CONFIRMATION.md) use five times the nominal error as a sensitivity benchmark. A large formal signal alone cannot establish a planet.

| Measurement | Expected signal and attainable precision | Decision |
| --- | --- | --- |
| Independent transit | 187 ppm needs a combined depth error around 37 ppm. Gaia gives 918 ppm. Five CHEOPS visits and 76 calibrated LCO frames miss d. | Check newly released observations first. Stop fitting a survey when the timing or precision fails. |
| Independent velocities | The nominal 0.803 m/s needs about 0.16 m/s precision. Current results have about 0.32 m/s error and shift under alternate reductions. | Search for new spectra and published time series. Preserve the instrument split. Do not stack alternate velocity reductions. |
| Changes in the timing of b and c | Two CHEOPS visits overlap known transits. A perturber should leave a specific pattern after refitting period and epoch. | Run the [cycle 20 experiment](GOALS.md#cycle-20--look-for-a-gravitational-timing-signature) on the true cadence and report its sensitivity even if too weak. |
| Independent checks across multiple stars | [TESS-Keck Survey XX](https://doi.org/10.26093/cds/vizier.22720032) provides velocity dates and errors independent of a [fixed public transit list](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59). | If no new direct measurement is decisive, match the whole survey. Include HIP 8152. Do not promote an already confirmed planet as a discovery. |
| More blend searches | The [last test](GOALS.md#cycle-19-results--14-december-2026) rejected one specific bright optical twin. Several faint scenarios remain viable. | Prioritize new imaging or a concrete false-positive prediction that can be distinguished at measured precision. |

## Rules for this run, recorded before the fits

**Cycle 20.** Start with the [Hobson et al.](https://arxiv.org/abs/2605.27002) circular solution for b and c. Use their masses (7.39 and 9.00 Earth masses), stellar mass 0.838 solar masses, published transit geometry and the [fixed clocks](analysis/ground.py). Use physical transit profiles on the native cadence. Exclude flagged cadences and overlaps. Test shape and baseline assumptions, propagate correlated errors and remove a separate linear ephemeris from each planet. Compare numerical accuracy with the size of the predicted signal. If the predicted total signal is under one standard error even with optimistic noise, a large fitted coefficient requires an investigation of other causes.

**Cycle 21.** Use every matched TESS-Keck host with at least 20 distinct measured nights and a fixed photometric peak having at least three good events, signal-to-noise ≥6, positive depth, no reported TOI alias, repetition or rotation alias, and no single event supplying more than half of the statistic. Exclude periods within 1% of a listed planet or an ExoFOP period, including factors of two and three in either direction. Check the host identifiers and positions. Fit the circular signal at the published transit phase, allowing instrument offsets, linear drift and both quadratures of known orbital clocks. Resample by night. Require a positive amplitude, one-sided tail under 0.01 after accounting for **all** eligible tests and stability to omitting nights to trigger confirmation work. Use established transiting planets as positive controls. Treat missing catalog entries and unknown stellar activity as possible confounders. A pass would justify further observations.

## Decisions after cycles 20–22

The 19-source HIP 8152 inventory reproduced the existing coverage after retries. The [timing forecast](GOALS.md#cycle-20-results--14-december-2026) gives at most 0.12 standard errors over the tested configurations. More timing fits to those visits would have little power. The [survey](measurements/tks_screen.csv) found one candidate worth investigating, TOI-669. It has a prior claim. The [new checks](TOI669.md) distinguish the existing two-instrument evidence from separate observations with inadequate precision.

Next, test the stellar and instrumental alternatives against actual activity indicators and other stars observed on the same nights. A planet with a 2.71 m/s amplitude would need about 0.54 m/s uncertainty on a separate fitted amplitude for a nominal five-error measurement. A 484 ppm dip needs about 97 ppm on the fitted depth. Neither limit refers to per-exposure noise. Prioritize instruments with sufficient coverage at those scales. Keep HIP 8152 first for new releases. Preserve an independent instrument or unexamined epochs where possible when extending the search beyond Keck.

## Reproduce the surveys

From [analysis](analysis/) with a Python 3.12 environment, run the following commands. The [additional pins](analysis/survey-requirements.txt) include the original package list and the simulation and Gaia readers.

```sh
python -m pip install -r survey-requirements.txt
sh survey_replay.sh all
```

The [runner](analysis/survey_replay.sh) checks package versions, then tests orbital integration, transit geometry, FITS identities and time axes before measuring signals. Stages 20–27 cover HIP 8152 timing, the TESS-Keck survey, TOI-669 follow-up, Keck comparisons, HARPS, spectral profiles, resolved Gaia photometry and subarcsecond images. Stages 28–31 test transit densities, separate spectroscopy and photometry, Keck detector frames and Gaia trajectories. Use `sh survey_replay.sh followup` for just those four. Stage 32 connects binary velocities, transits and stellar lines using the original Keck CCD images. Use `sh survey_replay.sh binary` to run that stage alone. Stage 33 checks the individual Gaia spectra, two possible blends and the Keck images. Run it with `sh survey_replay.sh spectra`. The default `sh survey_replay.sh` runs stages 20–27. Each stage can run alone with its numbered shell script. Their cached archive files and intermediate calculations stay in the ignored analysis directory. A first run uses the network. A later run can reuse the same local downloads. A live catalog change may require investigation before a new census can be compared with this one.

## Next decision

The [HARPS screen](GOALS.md#cycle-24-results--14-december-2026) added six tests and no survivor. The [Gaia field](TOI669.md#what-gaia-saw-before-tess) narrows the set of resolved blend explanations, but [injection tests](TOI669.md#how-faint-a-close-companion-could-gaia-detect) show the missing sensitivity to faint close companions. The [line-shape prediction](TOI669.md#do-line-shapes-follow-the-orbit) failed in the reserved subset. Check new releases for both hosts first. The [density test](TOI669.md#can-both-transits-come-from-the-same-star) admits both a common host and blends. Run `sh cycle28.sh` after the survey stages. The [new spectra and infrared data](TOI669.md#what-did-the-other-spectrographs-see) lack the required sensitivity. Run `sh cycle29.sh` to reproduce them. The [Keck detector analysis](TOI669.md#did-the-two-keck-nights-resolve-a-companion) in `sh cycle30.sh` leaves an ambiguous feature. The [Gaia trajectory test](TOI669.md#does-gaia-see-the-keck-feature) disfavors an equal-color source bright enough to explain that feature but misses a 484 ppm blend. [Moving-line tests](TOI669.md#can-an-eclipsing-star-move-the-measured-spectrum) disfavor the two best slow-rotation alternatives. Four rapid-rotation fits remain close to the red detection limit. [Three additional Keck regions](TOI669.md#three-more-wavelength-regions) and [Gaia spectra](TOI669.md#do-gaias-individual-spectra-settle-the-orbit) lack power on those four predictions. Check new observations first, then broaden the independent velocity search to older survey stars. Retain the distinction between corroborating a prior claim, independently establishing a planet and making a new discovery.
