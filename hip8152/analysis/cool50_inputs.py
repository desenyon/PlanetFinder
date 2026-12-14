"""Independent early-M comparison spectra registered away from the five test regions."""

import csv
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from cool50_search import census
from gaia669_epoch_inputs import comparison
from sky42 import HERE, ORDERS, C, acquire, calibrate, peak, profile, raw, reference

ANCHORS = [4404, 4633, 4757, 5020, 5420, 6090, 6400, 6605, 6729]


def library():
    positions = census()
    acquire()
    with (HERE / "cool50.tsv").open() as f:
        entries = list(csv.DictReader(f, delimiter="\t"))
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(comparison, entries))
    lag, original = calibrate()
    models = {"original": {m: pair[1] for m, pair in original.items()}}
    offset = lag - float(next(r["rvz_radvel"] for r in entries if r["id"] == "GJ 887"))
    primary = reference()
    original_data = fits.getdata(raw / "gj887feros.fits", 1)[0]
    reference_gj = (
        C * np.log(original_data["WAVE"].astype(float)),
        original_data["FLUX"].astype(float),
    )
    table = []
    for row in entries:
        name = row["id"]
        f = raw / row["file"]
        h = fits.getheader(f)
        assert (
            h["INSTRUME"] == "FEROS"
            and h["OBJECT"] == row["object"]
            and h["SPECSYS"] == "BARYCENT"
        )
        d = fits.getdata(f, 1)[0]
        x = C * np.log(d["WAVE"].astype(float))
        y = d["FLUX"].astype(float)
        offsets = []
        for mid in ANCHORS:
            try:
                z, cc = peak(profile(x, y, mid), profile(*primary, mid), 100)
            except ValueError:
                continue
            if cc > 0.25:
                offsets.append(z)
        expected = offset + float(row["rvz_radvel"])
        observed = np.median(offsets) if offsets else np.nan
        spread = np.ptp(offsets) if offsets else np.nan
        ok = len(offsets) >= 7 and spread < 1.5 and abs(observed - expected) < 5
        if ok:
            models[name] = {m: profile(x, y, m, shift=observed) for m in ORDERS}
        # Manufacturer target coordinates use HHMMSS.ss and signed DDMMSS.ss.
        # Inspect the named components explicitly where the header disagrees.
        gap = other = np.nan
        if "ESO TEL TARG ALPHA" in h:

            def units(v):
                v = abs(v)
                return v // 10000 + (v % 10000) // 100 / 60 + v % 100 / 3600

            dec = h["ESO TEL TARG DELTA"]
            pointed = SkyCoord(
                15 * units(h["ESO TEL TARG ALPHA"]),
                np.sign(dec) * units(dec),
                unit="deg",
            )

            def distance(key, pointed=pointed):
                r = positions.loc[key]
                return pointed.separation(SkyCoord(r.ra, r.dec, unit="deg")).arcsec

            gap = distance(name)
            if name == "GJ 667 C":
                other = distance("GJ 667")
            if name == "GJ 887":
                other = distance("HD 217897")
        similarity = (
            np.median(
                [
                    np.corrcoef(
                        profile(x, y, m, shift=observed),
                        profile(*reference_gj, m, shift=lag),
                    )[0, 1]
                    for m in ANCHORS
                ]
            )
            if ok
            else np.nan
        )
        # The spectrum in the GJ 667 field is a mismatch control only.
        keep = ok and name != "GJ 667 C"
        table.append(
            {
                "label": name,
                "target_j2000_as": gap,
                "alternative_as": other,
                "gj887_correlation": similarity,
                "velocity_pass": ok,
                "header": h["OBJECT"],
                "anchor_count": len(offsets),
                "predicted_kms": expected,
                "measured_kms": observed,
                "spread_kms": spread,
                "helio_kms": h["ESO DRS BARYCORR"],
                "accepted": keep,
            }
        )
    df = pd.DataFrame(table)
    df.to_csv("cool50_validation.csv", index=False, float_format="%.9g")
    return models


if __name__ == "__main__":
    print(list(library()))
