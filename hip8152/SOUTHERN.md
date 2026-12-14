# Southern exposures at three predicted orbits

**The extra spectra cannot measure any of the proposed planetary amplitudes.** Two RAVE spectra of TOI-707 have favorable timing but km/s errors. The other measurements provide one epoch each on three separate instrument and star combinations.

## What the instruments measured

| Target | Instrument | Distinct visits | Catalog velocity in km/s |
| --- | --- | ---: | ---: |
| TOI-669 | RAVE | 1 | 50.99 ± 1.69 |
| TOI-669 | LAMOST | 1 | 44.86 ± 3.89 |
| TOI-707 | RAVE | 2 | 40.48 ± 1.11 and 40.85 ± 1.50 |
| TOI-707 | GALAH | 1 | 41.45 ± 0.21 |

We checked the [spectra](analysis/south48.tsv) against the positions and dates of the [catalog entries](measurements/south48_visits.csv). We used RAVE DR6 heliocentric velocities and their errors, the LAMOST redshift and its error times the speed of light, and the GALAH DR4 primary component velocity. The normalized RAVE spectra show the calcium triplet near its rest wavelengths. The single LAMOST DR12 spectrum combines three exposures. The four HERMES wavelength ranges cover one GALAH observation. The Data Central green channel is V in the access link. We verified the returned bands and wavelength coverage. The 6.13 km/s difference at TOI-669 is 1.44 times the combined formal error even before allowing an instrument offset.

### Nearly ideal phase separation, insufficient precision

RAVE observed TOI-707 in December 2004 and December 2007. The [28.988-day prediction](TOI707.md) puts them at phases 0.657 and 0.360. The nominal circular model predicts **−1.50 m/s** between these visits. RAVE measures **+370 ± 1,866 m/s**. The [amplitude error](measurements/south48_velocity.csv) is 1,165 m/s at that phase and at least 1,163 m/s even at the best phase. These estimates assume the fixed clock extrapolates accurately and treat catalog errors as independent. We did not count the single GALAH measurement as a third RAVE visit. Fitting a separate offset removes all velocity information from a singleton. The same limitation applies to the two different TOI-669 instruments.

## Which searches had usable controls?

- The [published AAPS recovery table](https://doi.org/10.3847/2515-5172/ad1cf0) contains 203 distinct stars. We matched every identifier through SIMBAD. [Two controls](measurements/south48_stars.csv), τ Cet and μ Ara, agree to within one arcsecond. The nearest entries to HIP 8152, TOI-669 and TOI-707 are respectively 2.47°, 22.71° and 4.25° away. This table covers the published injection sample only.
- The [raw AAT archive](https://docs.datacentral.org.au/archive/new-aat-archive/querying-new-aat-archive/) timed out at all three positions and both controls. Its raw UCLES coverage remains unknown. The separate [Data Central](https://datacentral.org.au/vo/) GALAH queries returned both controls and one TOI-707 spectrum.
- [SkyMapper DR4](https://skymapper.anu.edu.au/) yielded [144 distinct exposure starts](measurements/south48_images.csv) across the three fields. No exposure overlapped the nominal transit windows. The same holds for timed optical and infrared products in the [CADC archive](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/), excluding TESS. The closest of 50 NEOSSat products near TOI-707 is 316 hours from the center. The VLASS entries near the HIP 8152 and TOI-669 windows are radio survey mosaics, with no time-resolved stellar optical flux. Entries lacking both time bounds were not scored.

## Reproduce the tests

Run `sh survey_replay.sh southern` from [analysis](analysis/). The [inputs](analysis/south48_inputs.py) use [SIMBAD](https://simbad.cds.unistra.fr/), [RAVE DR6](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=III/283), [LAMOST DR12](https://www.lamost.org/dr12/), [GALAH DR4](https://www.galah-survey.org/dr4/the_spectra/), the AAPS table and image metadata. The Data Central FITS checks verify both checksums, then hash all detector samples and header cards apart from the generated timestamp and checksums. The [verifier](analysis/cycle48_verify.py) independently solves the velocity fit with free offsets and injects both velocity signs. Run `python south48_inputs.py` separately to retry the live AAT search. Timeouts do not count as empty results.
