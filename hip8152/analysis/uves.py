"""UVES split-spectrum relative-shift diagnostic. No sub-m/s calibration is assumed."""

from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
import pandas as pd
from independent_flux import btjd, P, E

C = 299792458.0


def spectrum(path):
    with fits.open(path) as h:
        hdr = h[0].header
        assert hdr["OBJECT"] == "HIP8152" and hdr["SPECSYS"] == "TOPOCENT"
        t = btjd([hdr["MJD-OBS"] + hdr["EXPTIME"] / 172800], "MJD")[0]
        bc = hdr["ESO QC VRAD BARYCOR"] * 1000
        d = h[1].data[0]
        w = d["WAVE"].astype(float)
        y = d["FLUX_REDUCED"].astype(float)
        err = d["ERR_REDUCED"].astype(float)
        ok = np.isfinite(y + err + w) & (err > 0) & (y > 0)
        continuum = gaussian_filter1d(np.where(ok, y, 0.0), 80)
        m = ok & (continuum > 1000) & (y < 1.45 * continuum) & (y > 0.07 * continuum)
        return t, bc, w[m], y[m] / continuum[m], err[m] / continuum[m]


def chunks(first, second, shift=0):
    _, bc1, w1, f1, e1 = first
    _, bc2, w2, f2, e2 = second
    # Inject in the second epoch's stellar wavelengths for a numerical recovery test.
    w2 = w2 * np.exp(shift / C)
    f = CubicSpline(w1, f1)
    out = []
    for start in range(4780, 5720, 20):
        good = (w2 >= start) & (w2 < start + 20)
        if good.sum() < 1100:
            continue
        w = w2[good]

        # A positive relative RV redshifts the second spectrum.
        def residual(dv):
            u = w * np.exp((bc2 - bc1 - dv) / C)
            sig = np.hypot(e2[good], np.interp(u, w1, e1))
            return (f(u) - f2[good]) / sig

        def loss(dv):
            z = residual(dv)
            return np.sum(np.log1p((z / 3) ** 2))

        best = minimize_scalar(loss, bounds=(-3000.0, 3000.0), method="bounded")
        out.append((start, best.x))
    return np.array(out)


def run():
    first, second = [spectrum(f) for f in sorted(Path("raw").glob("ADP.2025*.fits"))]
    t = np.array([first[0], second[0]])
    dv = np.diff(-0.803 * np.sin(2 * np.pi * (t - E) / P))[0]
    a = chunks(first, second)
    inj = chunks(first, second, shift=100.0)
    delta = inj[:, 1] - a[:, 1]
    assert abs(np.median(delta) - 100) < 0.02
    rows = []
    for label, mask in [
        ("all", a[:, 0] > 0),
        ("blue", a[:, 0] < 5240),
        ("red", a[:, 0] >= 5240),
    ]:
        v = a[mask, 1]
        center = np.median(v)
        rows.append(
            dict(
                region=label,
                chunks=len(v),
                median_ms=center,
                mad_sigma_ms=1.4826 * np.median(abs(v - center)),
                candidate_only_ms=dv,
                injection_ms=np.median(delta[mask]),
            )
        )
    out = pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv("uves.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    run()
