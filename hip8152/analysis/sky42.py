"""Atmospheric and stellar references for the remaining red Keck orders."""

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from extra669_inputs import REF
from gaia669_epoch_inputs import comparison
from moving669_orders import CORE, C, air, peak, profile, raw, reference
from scipy.ndimage import percentile_filter
from toi669_inputs import check

HERE = Path(__file__).resolve().parent
ORDERS = {6858: 537, 6992: 478, 7132: 416, 7278: 352, 7588: 215, 7925: 64}


def acquire():
    raw.mkdir(exist_ok=True)
    for file in ["sky42.tsv", "gaia669_comparison.tsv", "toi669.tsv"]:
        with (HERE / file).open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if file == "sky42.tsv":
                    if row["file"].endswith(".fits"):
                        comparison(row)
                    else:
                        check(dict(row, sha256=row["canonical_sha256"]))
                elif row["file"] == "gj887feros.fits":
                    comparison(row)
                elif row["file"] == REF:
                    check(row)
    assert (raw / REF).exists()


def sky():
    stars = []
    for key, name in [("reg", "Regulus"), ("ach", "alpha-Eri"), ("altair", "Altair")]:
        path = raw / (key + ".fits")
        h = fits.getheader(path)
        assert (
            h["INSTRUME"] == "FEROS"
            and h["OBJECT"] == name
            and h["SPECSYS"] == "BARYCENT"
        )
        d = fits.getdata(path, 1)[0]
        w = d["WAVE"].astype(float) / (1 + h["ESO DRS BARYCORR"] / C)
        y = d["FLUX"].astype(float)
        use = (w > 6710) & (w < 8050) & (y > 0)
        x = w[use]
        flux = y[use]
        continuum = percentile_filter(flux, 80, size=151)
        stars.append((x, flux / continuum))

    def transmission(w):
        return np.median([np.interp(w, x, y) for x, y in stars], axis=0)

    return transmission


def anchor(transmission):
    rows = []
    for name in ["oxygen", "water"]:
        # HITRAN .par vacuum wavenumbers in inverse cm.
        lines = np.array(
            [
                (1e8 / float(r[3:15]), float(r[15:25]))
                for r in (raw / (name + "42")).read_text().splitlines()
            ]
        )
        a = lines[(lines[:, 0] > 6820) & (lines[:, 0] < 7810)]
        w = air(a[np.argsort(-a[:, 1])[:70], 0])
        trial = np.arange(-110, 111)
        flux = np.mean(transmission(w[:, None] * (1 + trial / C)), axis=0)
        rows.append(
            {
                "species": name,
                "available": len(lines),
                "used": len(w),
                "velocity_kms": trial[np.argmin(flux)],
                "on_line": flux.min(),
                "shift_3A": np.mean(transmission(w + 3)),
            }
        )
    return pd.DataFrame(rows)


def clean(mid, transmission):
    grid = CORE[:, None] - np.arange(-45, 90.1, 1.25)[None, :]
    return transmission(mid * np.exp(grid / C)).min(axis=1) >= 0.97


def calibrate():
    f = raw / "gj887feros.fits"
    assert fits.getheader(f)["OBJECT"] == "HD-217987"
    d = fits.getdata(f, 1)[0]
    primary = reference()
    x = C * np.log(d["WAVE"].astype(float))
    flux = d["FLUX"].astype(float)
    offsets = []
    for mid in [4404, 4633, 4757, 5020, 5420, 6090, 6400, 6605, 6729]:
        z, cc = peak(profile(x, flux, mid), profile(*primary, mid), 100)
        if cc > 0.25:
            offsets.append(z)
    assert len(offsets) >= 7 and np.ptp(offsets) < 1.5
    lag = np.median(offsets)
    return lag, {
        m: (profile(*primary, m, blur=0.9), profile(x, flux, m, shift=lag))
        for m in ORDERS
    }


if __name__ == "__main__":
    acquire()
    tell = sky()
    print(anchor(tell))
    print("Calibration offset", calibrate()[0])
    print({m: int(sum(clean(m, tell))) for m in ORDERS})
