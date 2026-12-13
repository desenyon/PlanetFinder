"""Check FFI aperture sensitivity, including decorrelation against image motion."""

import numpy as np
import pandas as pd
from astropy.io import fits

from ffi import extract
from vet import events, fit, mad, measure, model, windows


def aperture_check():
    obs = windows(tic=437259912, sectors=[9, 63, 90])
    (p, e, h, _), _ = fit(obs, 11.5377, 1549.24, 1.84)
    with fits.open("data/437259912-s100.zip") as f:
        a = f[1].data
        keep = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t = a["TIME"][keep].astype(float)
        cube = a["FLUX"][keep].astype(float)
    y, x = np.mgrid[:11, :11]
    r = np.hypot(y - 6, x - 5)
    sky = (r > 3.6) & (
        np.nanmedian(cube, axis=0) < np.nanpercentile(np.nanmedian(cube, axis=0), 50)
    )
    bg = np.median(cube[:, sky], axis=1)
    cube -= bg[:, None, None]
    cent = cube[:, r <= 2.3]
    xcen = (cent @ (x[r <= 2.3] - 5)) / cent.sum(axis=1)
    ycen = (cent @ (y[r <= 2.3] - 6)) / cent.sum(axis=1)
    rows = []
    for radius in [1.1, 1.65, 2.1, 2.3, 2.9, 3.1]:
        o = extract(437259912, 100, radius)
        normal, err = measure([o], p, e, h)

        def adjusted(shift, o=o):
            coefs = []
            w = []
            for _, n, dt, flux, sig in events([o], p, e, h, shift):
                times = dt / 24 + e + n * p + shift
                aux = np.stack(
                    [np.interp(times, t, v) for v in (xcen, ycen, bg)], axis=1
                )
                A = np.column_stack([np.ones_like(dt), dt, aux, -model(dt, h)])
                M = np.linalg.pinv(A)
                coefs.append((M @ flux)[-1])
                w.append(1 / np.sum(M[-1] ** 2))
            if not w:
                return np.nan
            return np.average(coefs, weights=w)

        shift_depths = np.array([adjusted(s) for s in np.linspace(0.45, p - 0.45, 120)])
        rows.append(
            [
                radius,
                normal,
                err,
                adjusted(0),
                mad(shift_depths),
                np.nanmax(shift_depths),
            ]
        )
    df = pd.DataFrame(
        rows,
        columns="radius_pixels depth_ppm formal_ppm adjusted_ppm shift_mad_ppm max_shift_ppm".split(),
    )
    print(df.round(1).to_string(index=False))
    df.to_csv("results/apertures.csv", index=False)


def deep_check():
    # No clipping on flux amplitude. Inspect both phases at the measured period.
    f = np.load("results/293563017_fit.npz")
    p = float(f["p"])
    rows = []
    for s in [4, 70, 97]:
        with fits.open(f"data/293563017-s{s}.zip") as hd:
            a = hd[1].data
            ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
            t = a["TIME"][ok].astype(float)
            image = a["FLUX"][ok].astype(float)
        flux = image[:, 4:8, 4:8].mean(axis=(1, 2)) - np.median(image, axis=(1, 2))
        n = int(0.9 / np.median(np.diff(t)))
        z = 1e6 * (
            1
            - flux
            / pd.Series(flux).rolling(n, center=True, min_periods=5).median().values
        )
        for n in np.unique(np.rint((t - 2447.77) / p)):
            dt = t - 2447.77 - p * n
            if (abs(dt) < 0.05).sum() >= 4:
                rows.append([s, n, 2447.77 + n * p, np.median(z[abs(dt) < 0.05])])
    df = pd.DataFrame(rows, columns=["sector", "cycle", "btjd", "deep_ppm"])
    df.to_csv("results/binary.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    aperture_check()
    deep_check()
