# Checking velocity matches against separate observations

**The 2.907-day HD 189733 signal fails independent checks. A 1.010-day signal at TOI-1736 disappears when we model its known eccentric planet.** Neither case supports a planet of the size and mass implied by the initial screen. The tests leave room for small signals below their sensitivity. [TOI-669](TOI669.md) remains the strongest lead and has a prior claim.

## What the surveys added

The [California Legacy Survey](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/255/8) and [Tal-Or et al. corrected Keck velocities](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/484/L8) provide 104,720 and 64,480 rows. We checked their sorted contents against hashes, including duplicates. Of 719 and 1,699 target entries respectively, 27 in the second catalog lack usable positions. The [sky match](measurements/legacy34_hosts.csv) found five California and 28 corrected Keck entries within 6″ of ExoFOP. All matched stars reconciled to their listed exposure counts with unique times. Elsewhere the catalogs have mismatched counts and some repeated times. A small position match can miss high proper motion stars. Neither lead gained additional observations from these matches.

Four unlisted transit predictions met the [earlier selection criteria](PLAN.md). All appear in both surveys. We used the California series as primary and the other as a check. At HD 189733, 94 timestamps differ by less than two minutes. We never combined the two reductions. The [extended screen](measurements/legacy34_screen.csv) corrects for 66 predictions across the surveys, including the earlier 62. Of [six transiting controls](measurements/legacy34_controls.csv), HD 97658 b and HD 17156 b cleared the raw one-percent threshold. Missing other known planets shows the limits of the screen. An error in a short period can add up over the decade between surveys. For HD 189733, a period difference of 13.86 seconds shifts the oldest observation by about 45 degrees.

## HD 189733

The [frozen transit search](https://github.com/eumemic/exoplanets/tree/e2eee928fd621f75c1621f6b4206d34bb222ae59) gives TIC 256364928, period 2.9070463727 days, center 2420.0621437 in BJD TDB minus 2457000, duration 3.011 hours and depth 103 ppm. The initial velocity match is 19.95 ± 1.78 m/s. Its corrected sign-test fraction of 0.00066 is the resolution floor of the 100,000 randomizations after multiplying by 66. The following checks explain why that match fails.

### Photometry

We [recovered the TESS light curves](analysis/hd189733.tsv) in sectors 41, 54 and 81. The [sector 14 cutout](analysis/legacy_transit.py) spans detector columns 21–43, outside the active science area. We checked target identifiers, position, cadence and time standard. For each candidate window we masked ±1.6 hours around the known giant's primary and secondary conjunctions. We fitted a fixed trapezoid and local quadratic over ±8 hours with coverage cuts on both sides. Equal weighting of the [21 measured events](measurements/legacy34_events.csv) gives **97 ± 40 ppm**. The per-sector means are 30 ± 22, −5 ± 56 and 261 ± 81 ppm. Raw aperture flux gives just 29 ± 21 ppm overall. Our [controls and alternate fits](measurements/legacy34_transit.csv) recover all 32 accepted giant-planet events and the small injected signal. Among [199 displaced phases](measurements/legacy34_phase.csv), the smoothed rank fraction is 0.03. These controls share data and the original transit period was selected from the light curves.

We identified [17 ESASky CHEOPS visits](analysis/hd189733_cheops.tsv). Three sample the candidate without overlapping the giant's primary. A fourth also crosses the giant's transit and was kept separate. We [fixed the test before fitting](https://github.com/desenyon/PlanetFinder/commit/bc79cd4). We used the barycentric midpoint, discarded flagged samples, and fitted each visit with an offset, slope, background, two roll harmonics and the expected secondary eclipse of the giant. Only one of the three visits has observations on both sides of the proposed event.

| [CHEOPS observation](measurements/legacy34_cheops.csv) | Samples in window | Fitted depth (ppm) | Control scatter (ppm) |
| --- | ---: | ---: | ---: |
| 1521999 | 172 | −1 ± 64 | 89 |
| 1529382 | 248 | −28 ± 42 | 93 |
| 1563882 | 179 | 81 ± 60 | 116 |

For the [combined result](measurements/legacy34_joint.csv) we used the larger of formal, spacecraft-orbit and control scatter for each visit. We also checked the spread between visits. The result is **8 ± 56 ppm**. Adding curvature yields 44 ± 72 ppm and dropping the second roll harmonic gives 7 ± 57 ppm. Injections of 103 ppm recover within 1% in the fixed fit. The nominal depth is 1.68 error scales from the combined measurement. This provides no corroboration and is insufficient to exclude a 103 ppm transit.

### Velocity and physical interpretation

Three observations from the old Keck detector received high weight because the original screen estimated additional scatter only for instruments with at least five exposures. Also, one later night around a transit of b contributed 71 of the 123 exposures. Removing that night alone left the original match. Removing both leverage sources reduced it to **3.62 ± 3.18 m/s**. Giving every night equal total weight across all observations gives **5.43 ± 3.05 m/s** at the fixed phase. That test has a raw sign-reversal fraction of 0.03894.

[Independent SOPHIE measurements](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/495/959) give **−3.65 ± 2.91 m/s** over 33 observations on 22 nights while recovering the known planet's approximately 201 m/s amplitude. The [comparison table](measurements/legacy34_velocity.csv) also includes a free cosine diagnostic under equal night weights. Its values differ slightly from the fixed-phase fit. Ten dates in [Teklu et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/702/A68) were absent from the California series. Five lack a Keck identifier in this table. These ten nights give −5.16 ± 8.74 m/s as a diagnostic. The VizieR column labels say km/s. Values on 22 isolated, nearly simultaneous exposures correlate at 0.9999 with the California measurements and have 0.992 times their dispersion in m/s. We used the numeric values as m/s, consistent with the giant's recovered amplitude.

Using 0.806 solar masses and 0.756 solar radii from the Kokori row in the [NASA archive](https://exoplanetarchive.ipac.caltech.edu/overview/HD%20189733%20b), an undiluted 103 ppm transit gives about 0.84 Earth radii. The original orbit implies about 39 Earth masses and [a density near 361 g/cm³](measurements/legacy34_physical.csv). The longest central circular transit for this small object is about 2.13 hours. Limb darkening, eccentricity or dilution change this estimate. The original circular, single-host interpretation is physically implausible and the independent velocities contradict its predicted amplitude.

## TOI-1736

The [equal-night sensitivity check](measurements/legacy34_balance.csv) used the same 66 transit clocks. TOI-669 still passes at 2.69 ± 0.51 m/s, and HD 189733 drops out. A new match at TOI-1736 has a period of 1.01038699279 days and predicted center BTJD 1790.85072267. The discovery statistic is conditional on the original circular approximation for the other planets.

The known giant c has a velocity amplitude near 198 m/s and eccentricity 0.3685. We solved Kepler's equation using the [TESS-Keck orbit](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/272/32). Treating the reference epoch as inferior conjunction reproduces the published amplitude and lowers the TKS residual scatter to 6.17 m/s. Using periastron instead leaves 82.56 m/s. We then allowed first-order changes in period, epoch, eccentricity and argument of periapsis, alongside a drift, instrument offsets and both quadratures of b.

| [Model and series](measurements/legacy34_eccentric.csv) | Short-period amplitude (m/s) | Known b (m/s) | Residual scatter (m/s) |
| --- | ---: | ---: | ---: |
| Circular control, TKS, equal nights | 15.11 ± 3.70 | 4.05 ± 3.80 | 46.12 |
| Eccentric control with local changes, TKS, equal nights | 0.15 ± 0.55 | 4.02 ± 0.48 | 6.16 |
| Eccentric control with local changes, TKS, survey weights | −0.02 ± 0.51 | 3.97 ± 0.45 | 6.17 |
| Eccentric control with local changes, SOPHIE, survey weights | −0.53 ± 0.60 | 4.09 ± 0.62 | 5.03 |

The [152 SOPHIE measurements](https://doi.org/10.26093/cds/vizier/bc-n8/lie) cover 151 nights. They recover b and are incompatible with the preliminary 15 m/s prediction. A flexible five-harmonic description of c also removes the large signal. The corrected data leave no significant velocity evidence for the proposed orbit. This diagnoses the velocity match and does not determine the origin of the 25 ppm photometric peak.

## Replay

Run `sh survey_replay.sh legacy` from [analysis](analysis/) with the [pinned environment](PLAN.md#reproduce-the-surveys). The [checks](analysis/cycle34_verify.py) compare the compact results, rebuild the CHEOPS weighted depth, verify injection responses and cross-check the eccentric orbit against an independent scalar root solver. The downloads remain local.
