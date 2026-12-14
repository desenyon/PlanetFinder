"""Interpolate calibrated TESS responses and register on the bright star."""

from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from astropy.io import fits

raw = Path("raw")


@lru_cache(None)
def response(sector, center):
    with fits.open(raw / f"hip_s{sector:04}_tp.fits") as h:
        x = h[2].header["CRVAL1P"] + center[0]
        y = h[2].header["CRVAL2P"] + center[1]
        cam, ccd = h[0].header["CAMERA"], h[0].header["CCD"]
    prefix = "tess2018" if sector < 4 else "tess2019"
    data = {}
    for path in sorted(raw.glob(f"{prefix}*-prf-{cam}-{ccd}-*.fits")):
        a, h = fits.getdata(path, header=True)
        assert h["NSAMP"] == 9 and a.shape == (117, 117)
        data[(h["CCD_CREF"], h["CCD_RREF"])] = a
    assert len(data) == 4
    xs, ys = np.array(list(data)).T

    def weight(x, xs, i):
        assert min(xs) <= x <= max(xs)
        return 1 - abs(i - x) / np.ptp(xs)

    return sum(weight(x, xs, i) * weight(y, ys, j) * d for (i, j), d in data.items())


def register(data, locations):
    sector, t, z, err, aux, A, center = data
    target = np.median(z[::5], axis=0)
    model = spline_filter(response(sector, tuple(center)), order=3)
    y, x = np.indices(target.shape)

    def profile(xc, yc):
        return map_coordinates(
            model,
            [58 + 9 * (y - yc), 58 + 9 * (x - xc)],
            order=3,
            mode="constant",
            prefilter=False,
        )

    def residual(v):
        return (target - v[2] * profile(*v[:2]) - v[3]).ravel()

    est = least_squares(residual, [*center, target.sum(), 0], x_scale="jac")
    assert est.success and np.linalg.norm(est.x[:2] - center) < 0.5
    amplitude = est.x[2]
    print(
        "sector",
        sector,
        "registration",
        np.round(est.x[:2] - center, 3),
        "relative residual norm",
        round(np.linalg.norm(est.fun) / np.linalg.norm(target), 4),
    )
    profiles = np.array(
        [profile(*(est.x[:2] + delta)) for delta in np.linalg.solve(A, locations.T).T]
    )
    return amplitude, profiles.reshape(len(locations), -1)
