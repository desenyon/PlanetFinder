"""Aperture photometry from TESSCut full-frame cutouts."""

import numpy as np
import pandas as pd
from astropy.io import fits

from inspect_lc import mad
from vet import events, regress


def extract(tic, s, radius=1.65):
    with fits.open(f"data/{tic}-s{s}.zip") as f:
        a = f[1].data
        t = a["TIME"].astype(float)
        image = a["FLUX"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t)
        t, image = t[ok], image[ok]
    ref = np.nanmedian(image, axis=0)
    y, x = np.mgrid[:11, :11]
    j, i = np.unravel_index(
        np.argmax(np.where(np.hypot(x - 5, y - 5) < 2.5, ref, -np.inf)), ref.shape
    )
    if ref[j, i] < 10:
        raise ValueError("off detector")
    r = np.hypot(x - i, y - j)
    sky = (r > 3.6) & (ref < np.nanpercentile(ref, 50))
    bg = np.nanmedian(image[:, sky], axis=1)
    target = r <= radius
    flux = image[:, target].sum(axis=1) - target.sum() * bg
    cad = np.median(np.diff(t))
    trend = (
        pd.Series(flux)
        .rolling(int(1.2 / cad), center=True, min_periods=5)
        .median()
        .values
    )
    z = 1e6 * (flux / trend - 1)
    ok = np.isfinite(z) & (abs(z) < 5 * mad(z)) & (bg < 500)
    return (s, t[ok], z[ok], mad(z[ok]))


def check(tic, ss, p, e, h):
    for s in ss:
        try:
            o = extract(tic, s)
        except ValueError:
            print(s, "off detector")
            continue
        print(s, len(o[1]), o[3])
        for _, n, x, y, sig in events([o], p, e, h):
            print(
                "cycle",
                n,
                "range",
                round(x.min(), 1),
                round(x.max(), 1),
                "depth,error",
                np.round(regress(x, y, sig, h)[:2]),
            )
        print(
            "in window",
            [
                (int(n), int(np.sum(abs(o[1] - n * p - e) < h / 48)))
                for n in np.unique(np.rint((o[1] - e) / p))
            ],
        )


if __name__ == "__main__":
    check(437259912, [36, 100], 11.53778319, 1549.22888, 2.139)
    check(293563017, [4, 70, 97], 12.6889954, 2455.511154, 4.268)
