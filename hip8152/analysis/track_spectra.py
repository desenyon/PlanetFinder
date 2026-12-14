"""Align the primary in HIRES and read barycentric ESPRESSO spectra for cycle 19."""

from pathlib import Path

import numpy as np
from astropy.io import fits
from blend_input import BANDS, STEP, read
from hires_fetch import visits
from hires_lines import PIX, START, U, X, normalized, orders
from independent_flux import E, P
from scipy.interpolate import CubicSpline
from scipy.signal import correlate

C = 299792.458


def espresso():
    files = [
        Path(line.split()[1])
        for line in Path("spectra.sha256").read_text().splitlines()
    ]
    wavelength = fits.getdata(files[0])[0]["WAVE"]
    grid = wavelength[(wavelength > 4490) & (wavelength < 5710)]
    assert np.max(abs(C * np.diff(np.log(grid)) - STEP)) < 1e-4
    target = sorted(read(p, grid) for p in files)
    t = np.array([bjd for bjd, y in target]) - 2457000
    assert len(t) == len(np.unique(t)) == 26
    rv = np.array([fits.getheader(p)["ESO QC CCF RV"] for p in files])
    # The primary's measured drift is negligible at 0.5 km/s sampling.
    assert np.ptp(rv) < 0.05
    y = np.stack([z for _, z in target])
    for i, (lo, hi) in enumerate(BANDS):
        a, b = np.searchsorted(grid, [lo, hi])
        sl = slice(a - 160, b + 160)
        yield ("blue" if i == 0 else "redder", t, C * np.log(grid[sl]), y[:, sl], 160)


def align(spec, ref):
    # Measure translation and stretch against the cycle 12 primary reference.
    # The absolute MAKEE wavelength zero points scatter by tens of km/s.
    y, good, _ = normalized(spec)
    z, mask, _ = ref
    a, b = [
        np.where(g[X], np.clip(f[X] - 0.85, -0.5, 0.2), 0)
        for f, g in [(y, good), (z, mask)]
    ]
    lags = np.arange(-70, 71)
    lag = lags[
        correlate(a - a.mean(), b - b.mean(), mode="full")[len(X) - 1 + lags].argmax()
    ]
    interp = CubicSpline(PIX[mask], z[mask])
    q = X.astype(float) - lag
    valid = good[X].copy()
    for _ in range(6):
        r = np.rint(q).astype(int)
        use = valid & mask[r] & mask[r - 1] & mask[r + 1]
        if use.sum() < 1750:
            return None
        line = interp(q)
        slope = interp(q, 1)
        design = np.column_stack(
            [
                line,
                U * line,
                U**2 * line,
                U**3 * line,
                line - 1,
                slope,
                U * slope,
                interp(q, 2),
            ]
        )
        p = np.linalg.lstsq(design[use], y[X][use], rcond=None)[0]
        if p[0] < 0.5:
            return None
        residual = y[X] - design @ p
        scale = 1.4826 * np.median(abs(residual[use] - np.median(residual[use])))
        valid &= abs(residual) < 6 * scale
        q += np.clip((p[5] + U * p[6]) / p[0], -0.6, 0.6)
    if scale > 0.08 or np.min(np.diff(q)) < 0.8:
        return None
    # Interpolate to a common primary grid. Fill rejected pixels with the
    # reference line, to avoid inventing residuals across detector defects.
    dest = X[100:-100]
    ok = valid & good[X]
    idx = np.searchsorted(q, dest)
    assert idx.min() > 1 and idx.max() < len(q) - 1
    both = ok[idx] & ok[idx - 1]
    if both.mean() < 0.90:
        return None
    flux = CubicSpline(q[ok], y[X][ok])(dest)
    return np.where(both, flux, interp(dest)) - 1


def hires():
    d = visits()
    d = d[d.available.eq(True)].copy()
    d["time"] = E + d.epoch * P + d.dt / 24
    assert len(d) == 84
    ref = d[d.koaid == "HI.20191020.39879.fits"].iloc[0]
    assert ref.control
    templates = {k: normalized(v) for k, v in orders(ref).items()}
    rows = []
    for row in d.itertuples():
        if row.koaid == ref.koaid:
            continue
        spec = orders(row)
        aligned = {k: align(v, templates[k]) for k, v in spec.items()}
        rows.append((row.time, aligned))
    for k in START:
        keep = [(t, a[k]) for t, a in rows if a.get(k) is not None]
        t = np.array([t for t, _ in keep])
        assert len(t) >= 15 and np.all(np.diff(t) > 0)
        wave = templates[k][2][X[100:-100]]
        x = C * np.log(wave)
        assert 1.2 < np.min(np.diff(x)) and np.max(np.diff(x)) < 1.45
        yield (
            "blue" if k < 4474 else "redder",
            t,
            x,
            np.stack([a for _, a in keep]),
            70,
        )
