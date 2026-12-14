# Kepler-1618 • Imaging and transit recovery

**14 December 2026 UTC. Both additional signals remain unconfirmed.** I located two public [Roman WFI](https://archive.stsci.edu/missions-and-data/roman) F146 exposures at KIC 9412623, measured companion sensitivity on the actual images and tested closer separations with [Gaia DR4](https://www.cosmos.esa.int/web/gaia/dr4) scans. The independent photometry still cannot resolve either predicted dip.

[Additional evidence](EVIDENCE.md) covers eight unsaturated Gaia windows, 20 catalog pairs, extra Kepler pixels and 20-second TESS light curves.

## The two Roman exposures

Program 1087, CAR-916.4, Kepler mega tile, PI Christina Hedges, covered this position on 10 October 2026. Each exposure lasted 28.46 seconds. Both resolved the cataloged stars approximately 5.46 and 5.78 arcseconds away. The stellar core saturated in both. I also checked the first raw reads, which already showed clipping or a plateau. The mosaic combines the same two exposures. Their midpoints preceded the closest predicted 18.617-day transit by about 97 hours, and the 11.159-day transit by about 13 hours.

For each detector, I propagated Gaia positions to the observing epoch, used 62 or 67 unsaturated stars to estimate the primary brightness from its wings, and used their measured profiles as artificial companions. Calibration by extrapolating the field stars’ fluxes with color gives primary flux estimates within 4% of the wing estimates. I tested 360 directions at each separation in steps of 0.1 magnitude. A successful recovery requires a valid local peak within 1.55 pixels in **both** exposures above each image's largest original filtered peak between 0.4 and 4.5 arcseconds. Both known neighbors exceeded these thresholds in both frames. The filter subtracts Gaussian smoothings at 0.6 and 1.7 pixels.

| Separation | Faintest tested F146 contrast with at least 95% recovery |
|---|---:|
| 0.40–0.60″ | No tested contrast reached 95% throughout this range |
| 0.75″ | 5.9 mag |
| 1.00″ | 6.9 mag |
| 1.50″ | 7.4 mag |
| 2.00″ | 7.6 mag |
| 3.00–4.00″ | 7.7 mag |

These tests add scaled point sources to reduced images. They reuse the same background, omit a new detector noise realization and cannot recover information lost to saturation. The peak threshold is empirical. No separate source inside that annulus can be excluded just because it set the threshold. The F146 contrasts cannot be applied directly to optical Kepler light.

## Close companions in the Gaia scans

I extracted 78 target crossings from the epoch images. For each valid 18-sample AF2–9 window, I compared the log power ratio of Fourier modes 3 and 1 with measurements from the same detector row, CCD and crossing group. I adjusted for subpixel position, combined CCDs per visit, and fitted the sine and cosine of twice the scan angle with a constant. A fixed pair of stars should broaden the profile preferentially along its separation axis.

The target amplitude relative to the comparison median was 0.00336. Of 202 comparison stars, 59 scored at least as high. I set a conservative screening threshold at the largest comparison score, 0.02388. As a check on the analytic model I shifted copies of the **measured target samples** in Fourier space, holding the combined photocenter fixed. At 50 milliarcseconds the 2.5 magnitude companion crossed the threshold at 60/60 angles. The 2.6 magnitude companion crossed at 43/60. The 3.0 magnitude companion crossed at 0/60.

These are simulations of stars with identical profile shapes and different fluxes. Pixel sampling, different stellar colors, shared calibration errors and the finite sample windows limit interpretation. This is not a resolved image at 50 milliarcseconds or an observatory-calibrated contrast curve. There is no established limit across the entire gap between the Gaia and Roman tests.

I also propagated the [previous companion orbits](../FOLLOWUP.md) through the Gaia scan model. For a mass ratio of 0.7, circular relative orbit of 60 AU, light ratio of 0.7 to the fourth power, and blended velocities, the combined screen flagged 73.85% of simulated orientations and phases. At 30 AU it flagged zero. For eccentricity 0.6 those numbers were 67.65% and 30.79%. The joint screen uses the union of failed tests on each orbit, since the Gaia measurements overlap. These fractions cannot be read as planet probabilities.

## Timing and precision

A separate inventory checked 51 calibrated Kepler full-frame midpoints in MAST. None fell within either nominal candidate box. Combining the earlier independent measurements with inverse-variance weights under an optimistic common-depth assumption gave +492 ± 395 ppm for the longer signal. This includes TESS, screened Gaia G, ZTF and NEOWISE W1. It counts each survey once and excludes alternative reductions of the same exposures. Different passbands, blending, stellar noise and uncertain future transit times make this a sensitivity estimate. A 71 ppm dip requires about 14 ppm uncertainty for a nominal fixed-time five-error detection.

As a control I refit the existing Q14–17 Kepler flux with the original frozen predictions, 29.4 minute cadence smoothing and a Matérn 3/2 covariance estimated outside predicted transits. I used the largest error from the fitted covariance, scatter between events and 401 shifted controls per signal. Positive depths mean dimming.

| Clock | Windows | Depth in ppm | Depth / error |
|---|---:|---:|---:|
| Known Kepler-1618 b | 42 | 63.1 ± 11.6 | 5.43 |
| 11.159 days | 21 | 35.2 ± 15.9 | 2.21 |
| 18.617 days | 14 | 49.1 ± 21.1 | 2.33 |

This is a robustness check on already examined observations. A method that recovered the known planet did not achieve comparable evidence for either candidate.

## Reproduce the image and reserved-quarter tests

Use Python 3.12 from the repository root. The first run needs public network access and roughly 2 GB of free working space. The data stay under the ignored data directory.

```sh
python -m pip install -r imaging/requirements.txt
python kcompanion.py --fetch
KEPLER_SAMPLE=single python -c "import kgather; assert kgather.download(9412623, hold=True)"
OPENBLAS_NUM_THREADS=1 python -m imaging.run --fetch
python -m imaging.verify
```

The last two steps reproduce the Roman recovery grid, Gaia controls and injections, joint orbit checks and Kepler control fits. With complete caches omit the fetch flag. The supplemental archive inventory and combined external precision estimate are contextual results from separate checks. Calibration versions at the public archives can change. The loader verifies the layout of the Gaia DR4 regional file.

**Credits.** NASA, STScI and MAST, Roman WFI program 1087 and Kepler. ESA/Gaia/DPAC, Gaia Collaboration et al. (2016, 2026), [DR4 citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/). See the [follow-up report](../FOLLOWUP.md) for the DPAC acknowledgment and the SDSS-IV APOGEE velocity sources.
