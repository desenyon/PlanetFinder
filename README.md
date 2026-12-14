# PlanetFinder · Kepler and TESS archive search

**Paused after cycle 50 · 14 December 2026.** [Saved goal and restart prompt](HANDOFF.md) · [Research log](hip8152/GOALS.md)

## [TOI-669 and the TESS-Keck Survey](hip8152/TOI669.md)

**TOI-669 is the strongest candidate. This project has no confirmed new discovery.** Only TOI-669 retained support across both weighting schemes in the [initial 66 velocity tests](hip8152/PLAN.md). [Two follow-up searches](hip8152/ESO.md) measured 92 predictions across 74 stars. The strongest match was a known stellar binary. Independent iSHELL, PFS and HIRES velocities did not reproduce the large HARPS amplitude at HD 73583. [Independent checks](hip8152/LEGACY.md) weakened the other two apparent matches, HD 189733 and TOI-1736. [Fraser (2026)](https://doi.org/10.5281/zenodo.24605133) already reported the candidate using the same TESS and Keck data.

- **Orbit.** Seven isolated transits give **484 ± 56 ppm**. The predicted 9.529-day orbit has an amplitude of **2.71 ± 0.50 m/s** in 62 Keck measurements and improves predictions in four of five seasons.
- **Instrument and star.** [Comparison with 66 other stars](hip8152/TOI669.md#did-the-spectrograph-move-other-stars-too) gives a common contribution of 0.14 ± 0.46 m/s. A possible [28.59-day line-width pattern](hip8152/TOI669.md#do-line-shapes-follow-the-orbit) failed on held-out spectra.
- **Host.** Two TESS images give conflicting locations. [Gaia resolved all eight tested neighbors](hip8152/TOI669.md#what-gaia-saw-before-tess) during one predicted transit and disfavors a recurring eclipse there under the tested timing and color assumptions. [Gaia astrometry](hip8152/TOI669.md#where-did-gaia-see-the-loss-of-light) lacks the sensitivity to locate the dip. [Faint close companions remain possible](hip8152/TOI669.md#how-faint-a-close-companion-could-gaia-detect).
- **Keck images.** [27 unsaturated exposures](hip8152/TOI669.md#did-the-two-keck-nights-resolve-a-companion) gave no secure companion detection. [Gaia does not recover the strongest feature](hip8152/TOI669.md#does-gaia-see-the-keck-feature) along either predicted path. [Two Gemini nights](hip8152/TOI669.md#did-gemini-see-the-keck-feature-on-either-night) showed no repeatable companion. [Earlier VISTA imaging](hip8152/TOI669.md#could-vista-separate-a-background-star) missed all 41 Ks injections at the estimated brightness of the feature on the background track. [Three unsaturated optical images](hip8152/TOI669.md#what-did-the-unsaturated-optical-images-show) lack sensitivity to the remaining cool-star blends.
- **Transit shape.** [Both signals can fit one stellar density](hip8152/TOI669.md#can-both-transits-come-from-the-same-star). Simulated diluted eclipses also fit within the measurement errors.
- **Moving stellar lines.** [New extractions from 60 Keck nights](hip8152/TOI669.md#can-an-eclipsing-star-move-the-measured-spectrum) disfavor two slowly rotating blends. [Atmospheric corrections](hip8152/TOI669.md#does-the-7588-å-excess-follow-earths-velocity) weaken two rapid-rotation examples. [Ten additional comparison spectra](hip8152/TOI669.md#does-a-different-cool-star-change-the-conclusion) leave two examples sensitive to the 7,132 Å region.
- **Separate observations.** [Gaia’s 27 spectra](hip8152/TOI669.md#do-gaias-individual-spectra-settle-the-orbit) give an uncertainty of about 274 m/s at the predicted phase. ASAS-SN, FEROS and [22 additional spectra](hip8152/TOI669.md#what-did-the-other-spectrographs-see) cannot establish this orbit independently. [NEOWISE sampled two events](hip8152/TOI669.md#independent-infrared-observations) with depth errors above 11,000 ppm.

The [simultaneous Gaia comparison](hip8152/TOI669.md#did-other-stars-dim-at-the-same-time) gives 1,142 ppm in a single predicted TOI-669 event. One of 19 out-of-transit pairs shows at least as large a dip.

The [independent CHEOPS search](hip8152/CHEOPS.md) checked 873 public light curves and measured 76 distinct predictions across two releases. The strongest initial result, at WASP-3, did not repeat in three additional visits. The [TOI-669 visit](hip8152/measurements/geneva36_toi669.csv) missed the predicted transit of c.

The [28.988-day signal at TOI-707](hip8152/TOI707.md) repeats across 27 usable TESS events at **248 ± 31 ppm**. [The shape](hip8152/TOI707.md#does-the-shape-distinguish-a-planet-from-a-deep-eclipse) still allows a deep eclipse on a nearby star. [Eight independent infrared events](hip8152/TOI707.md#do-other-telescopes-see-the-dip) lack the precision to establish the dip.

[Evidence and limitations](hip8152/TOI669.md) · [Reproduce cycles 20–50](hip8152/PLAN.md#reproduce-the-surveys) · [Search log](hip8152/GOALS.md)

## [A possible third planet at HIP 8152](hip8152/)

**Paused follow-up · 14 December 2026. HIP 8152 d remains unconfirmed.** This previously reported 5.839-day signal appears in 20 TESS transit windows with a depth of **187 ± 28 ppm**. It passes published TRICERATOPS thresholds under three imaging constraints. The probability depends on the modeled false positives.

- **Host star.** A [four-star fit](hip8152/GOALS.md#cycle-15-results--14-december-2026) gives **162 ± 43 ppm at HIP 8152**. It disfavors three catalog neighbors but cannot resolve close companions. [DES imaging](hip8152/GOALS.md#cycle-10-results--14-december-2026) constrains the wider of two possible offsets.
- **Motion.** The 120 Keck and VLT visits favor the predicted orbit at 2.0–2.49σ with published velocities and 3.17σ with a [new stellar template](hip8152/GOALS.md). A trend with Earth’s velocity lowers the latter to about 2.5σ. The fits share observations. [Keck comparison stars](hip8152/GOALS.md#cycle-11-results--14-december-2026) and [FEROS spectra](hip8152/GOALS.md#cycle-14-results--14-december-2026) did not resolve the uncertainty.
- **Independent photometry.** [Gaia](hip8152/GOALS.md#cycle-16-results--14-december-2026) gives 774 ± 918 ppm. [SPHEREx](hip8152/GOALS.md#cycle-9-results--14-december-2026) and [Hipparcos](hip8152/GOALS.md#cycle-13-results--14-december-2026) also lack precision. The [Las Cumbres sequence](hip8152/GOALS.md#cycle-18-results--14-december-2026) missed transit by over 20 hours.
- **Blends.** [Keck](hip8152/GOALS.md#cycle-12-results--14-december-2026), [RAVE](hip8152/GOALS.md#cycle-17-results--14-december-2026) and [Gaia](hip8152/GOALS.md#cycle-18-results--14-december-2026) spectra leave faint eclipsing stars possible. The bright companion suggested by a weak Gaia peak [failed a direct check with Keck and VLT](hip8152/GOALS.md#cycle-19-results--14-december-2026).

[Evidence and reproducible analysis](hip8152/) · [Confirmation plan and precision estimates](hip8152/CONFIRMATION.md)

## [Two signals near Kepler-1618](KEPLER1618.md)

Kepler recorded repeating dips at **11.159 days** and **18.617 days** in the same aperture as the known planet Kepler-1618 b. Both appear in observations reserved for follow-up. The source star, planetary interpretation and originality of each signal remain unverified. **This project has no confirmed new planet discovery.**

![Kepler-1618 transit measurements and checks](results/k5/9412623/kepler1618.png)

[14 December follow-up](FOLLOWUP.md) compares the two signals with shifted predictions across the search and tests hidden stellar companions using Gaia astrometry and APOGEE velocities.

[Roman and Gaia imaging tests](imaging/) measure how faint a nearby star could be detected and compare the two signals with the known planet in Kepler quarters 14–17.

### Saved search state

The original search ended on 13 December 2026. The single-planet host survey produced period searches for 1,230 targets and 1,205 per-target vetting files. Only [batches 1 through 8](results/k5/frozen/) have saved predictions. The [Kepler-1618 report](KEPLER1618.md) uses the 902-target comparison available at the time of analysis. Final survey-wide checks are incomplete.

The repository includes the search code, reports, figures, selected catalog extracts, frozen predictions and derived measurements. Raw telescope files, per-star search caches, the large first-pass events table, virtual environments and compiled libraries remain local. Some scripts require those inputs. Run new searches in a separate checkout to preserve the saved results.

**13 December 2026 · [Kepler search and validation](KEPLER.md)**

An unconfirmed 3.145872-day dip in the Kepler-334 field repeated in the four reserved quarters. A nearby companion or an eclipsing binary could explain it. A weaker 4.117616-day signal near Kepler-308 also warrants scrutiny. Neither establishes an original planet discovery.

## [TESS search of 426 more stars](ROUND3.md)

The TOI-2457 field shows evidence of overlapping transit signals. The revised 14.19526-day timing changes the inferred strength of the 3.291-day candidate. Neither is an original planet discovery. [Measurements and timing checks](ROUND3.md)

## [Second search and verification](ROUND2.md)

The stricter analysis retains **seven clean windows** for LP 792-16, including one in Sector 100. The revised period is 11.537728 days and the next predicted midpoint is 24 December at 13:17 UTC. [A public report from 1 November](https://doi.org/10.5281/zenodo.23858324) already describes this candidate. The second pass covers 180 stars and includes an additional search after masking listed signals. No new planet has been confirmed.

## First analysis, retained for comparison

The figures and measurements below use the original aperture extraction, including two Sector 100 windows later excluded by the quality check. Use the [revised timing](results/round2/437259912_predictions.csv) for observing.

![Measured transit profile and depths](results/transit.png)

## What the measurements show

| Quantity | Estimate |
|---|---|
| Host | [LP 792-16](https://simbad.u-strasbg.fr/simbad/sim-id?Ident=LP++792-16), Gaia DR3 3545594119595158912 |
| Position | RA 170.192252°, Dec −19.652749° at Gaia epoch 2016.0. Proper motion −354, −165 mas/yr in RA* and Dec |
| Distance | About 22.5 pc (73 light-years) from Gaia parallax 44.54 mas |
| Provisional period | 11.5377725 ± 0.0000244 days |
| Reference midpoint | 2458549.23009 ± 0.00382 BJD TDB |
| Duration | 2.21 ± 0.12 hours |
| Joint trapezoid depth | 837 ± 84 parts per million (ppm) |
| Conditional radius | About 1.2 Earth radii if the dip is a planetary transit on this star, using 0.379 solar radii × square root of depth. This ignores dilution, grazing geometry and limb darkening. |

Errors are formal fit errors. They omit residual instrumental correlations, search selection and stellar-parameter uncertainty. The depth-to-error ratio is not a discovery significance. A radius estimate gives no evidence about composition or habitability.

## What was already known

The [MAST Sectors 1–96 threshold crossing event table](https://archive.stsci.edu/missions/tess/catalogs/tce/tess2018206190142-s0001-s0096_dvr-tcestats.csv) contains 00437259912-01, updated June 3, 2026. Its period is 11.5377 days and its depth is 910 ppm. A threshold crossing is an automated flag. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=437259912) showed zero TOIs, community planet candidates and planet parameter entries when downloaded. No matching TIC appeared in the [NASA confirmed-planet and TOI tables](https://exoplanetarchive.ipac.caltech.edu/), ExoFOP TOI/CTOI exports, [Villanova eclipsing binaries](https://tessebs.villanova.edu/0437259912), [RAVEN tables](https://zenodo.org/records/19661443) or [ExoMiner++ Sectors 1–67 files](https://zenodo.org/records/15466293). Those catalogs have different coverage. Searches by TIC, Gaia, 2MASS and LP identifiers were inconclusive about prior literature. A catalog miss cannot establish novelty.

## Tests and remaining risks

1. **Timing across epochs.** The three two-minute SPOC light curves from Sectors 9, 63 and 90 give 11.537731 days. Applying that fit without retuning the timing to Sector 100 gives 804 ± 159 ppm with a 2.3-pixel extraction radius. Sector 100 was outside the archive search that flagged this target. This is a retrospective test from the same telescope. The Sector 36 cutout had no usable stellar image.
2. **Aperture choice.** Before motion correction, the new sector gives 43 to 804 ppm across six aperture radii. Regressing the local flux against measured image motion and background gives 705 to 940 ppm. The apertures share pixels and the 2.3-pixel choice followed inspection. The repeated measurements are correlated. [Aperture tests](results/apertures.csv)
3. **Period ambiguity.** A box search of the three SPOC sectors from 0.8 to 16 days ranks 5.768866 days slightly above 11.537769 days. At the longer period, the full data give 832 ± 73 ppm from the weighted individual depths and 140 ± 83 ppm halfway between events. This favors 11.54 days. Alternating events at that period give 754 ± 98 and 927 ± 108 ppm. The half-period alternative and a blended or unresolved binary still warrant checking. [Period search](results/437259912_bls.csv)
4. **Robustness.** The three-sector corrected and raw aperture light curves give depths of 840 ± 83 and 890 ± 87 ppm at the joint timing. The fixed-time fit remains positive when omitting any event. The strongest of 240 comparison phases gives a formal depth/error ratio of 3.03. These controls do not calibrate the full search's false-alarm probability. [Measurements](results/437259912_transits.csv) · [Comparison phases](results/437259912_controls.csv)
5. **Source of the light.** Difference images in the three original sectors peak within about 1.2 pixels of the expected position. The nearest Gaia DR3 entry in a 90-arcsecond cone is about 20 arcseconds away and much fainter (G 21.08 versus 11.77). Gaia RUWE is 1.45. Coarse TESS localization and Gaia cannot rule out an unresolved companion. No independent telescope or radial velocity confirmation was obtained.

### Observing opportunity

The original fit predicted **24 December 2026 at 13:25 UTC** (05:25 PST), with an approximate in-transit interval of 12:18–14:31 UTC. The formal timing uncertainty is five minutes. Allow at least an hour of baseline on each side and check site visibility. The [forecast](results/437259912_predictions.csv) gives approximate geocentric UTC midpoints from a linear ephemeris. The strongest next test would be spatially resolved photometry of the target and neighboring stars at a predicted event, ideally in multiple bands, plus a check halfway between events.

## Search boundaries and rejected leads

I used the 134 [TESS detection tables](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) available through Sector 109. They contained 343,215 rows on 68,793 distinct TIC IDs, including repeats from overlapping searches. I screened the published statistics, then inspected 246 two-minute light curves for 49 selected targets, including false-positive checks. This was a targeted TESS search. Kepler data were outside this run.

- **TIC 293563017** illustrates a serious selection effect. A 0.21% dip recurs every 12.69581 days. Initial clipping suppressed a roughly 3% eclipse at a different phase of that same period. Unclipped full-frame measurements recovered seven deep events, consistent with an eclipsing binary. [Deep-event audit](results/binary.csv)
- **TIC 322705950** showed an approximately 0.027% half-cycle dip in addition to the 0.115% main dip, with multiple Gaia sources near the aperture. It remains ambiguous.
- **TIC 61710094** had a previously reported [1.839-day signal](https://prod-ms-be.lib.mcmaster.ca/server/api/core/bitstreams/134f0f58-981b-4170-a2e9-bf454509d752/content#page=67). TIC 78893174 failed to repeat in Sector 109.

## Outer Solar System

![Recovery of known Sedna in two halves of Sector 5](results/sedna.png)

Two [TESSCut](https://mast.stsci.edu/tesscut/) Sector 5 images centered at (56.98639°, 7.62271°) and (55°, 5°) supplied 1,117 and 1,114 usable exposures. I removed the static field and common image variations, masked bright-star paths and aligned exposures along scaled and rotated versions of [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) predictions for Sedna as seen from TESS. Sedna was recovered within one pixel in each half. Outside a nine-pixel exclusion around Sedna, the strongest forward track by its weaker half scored 3.72 in each field, below the reversed-motion controls of 4.40 and 5.41. These are robust image scores, not Gaussian probabilities. **No additional moving object survived.** The limited fields and motion grid leave most of the sky and possible orbits untested. [Method background](https://arxiv.org/abs/2010.13791)

## Reproduce locally

The workspace contains the downloaded snapshot in `data/` and outputs in `results/`. Run from this directory with Python 3.12. The following uses cached inputs and regenerates the main results.

```zsh
uv venv --python 3.12 --allow-existing
uv pip install -r requirements.txt
source .venv/bin/activate
python screen.py
python rank.py
python compare.py
python followup.py
python controls.py
python moving.py
python blind.py
python diagnostics.py
python plot.py
python verify.py
```

The [screen](screen.py) and [ranking](rank.py) show the numerical cuts. Selection for detailed inspection was exploratory. The [fit](vet.py) uses quality-zero samples, rolling medians, local linear baselines and a trapezoid with ingress and egress each fixed at 15% of duration. [Target-pixel checks](pixels.py) and [motion controls](controls.py) supplement the fit. Run `python vet.py` and `python pixels.py` separately for TIC 322705950. The [raw input hashes](inputs.sha256) identify the local snapshot. No submission was made.
