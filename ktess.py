"""Evaluate the fixed Kepler-only timing on TESS, with and without timing-uncertainty smearing."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

from ffi import extract
from inspect_lc import mad
from kfit import R, cumulative_trapezoid, grid, phase, shape, signals

TIC = 158394479


def light(s):
    if s == 81 and not Path(f"data/qlp/{TIC}-81.fits").exists():
        return extract(TIC, s)[1:3]
    spoc = s in [74, 75, 80, 82]
    path = Path("data") / ("lc" if spoc else "qlp") / f"{TIC}-{s}.fits"
    with fits.open(path) as f:
        a = f[1].data
        t = a["TIME"].astype(float)
        y = a["PDCSAP_FLUX" if spoc else "KSPSAP_FLUX"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        t, y = t[ok], y[ok]
    return t, 1e6 * (y / np.median(y) - 1)


def test(s, r, shift=0):
    t, y = light(s)
    cad = np.median(np.diff(t)) * 24
    sig = mad(np.diff(y)) / np.sqrt(2.0)
    if not sig > 0:
        return []
    good = np.ones(len(t), bool)
    for name, (p, e, h) in signals().items():
        if name != "test":
            good &= abs(phase(t, p, e - 2167)) * 24 > h * 0.75 + 1.5
    n = np.rint((t + 2167 - r.bkjd - shift) / r.p)
    x = (t + 2167 - r.bkjd - shift - r.p * n) * 24
    template = shape([r.delta, r.dr, r.k, r.b])[0] / r.depth
    a = []
    for cycle in np.unique(n):
        m = good & (n == cycle) & (abs(x) < 4)
        u, z = x[m], y[m]
        if len(u) < 6:
            continue
        v = abs(u) > 1.25
        if (
            (u < -1.25).sum() * cad < 1
            or (u > 1.25).sum() * cad < 1
            or (abs(u) < 0.42).sum() * cad < 0.4
        ):
            continue
        b = z - np.polyval(np.polyfit(u[v], z[v], 1), u)
        keep = abs(b) < 5 * sig
        if (keep & (abs(u) < 0.42)).sum() * cad < 0.4:
            continue
        u, b = u[keep], b[keep]
        for blurred in [0, 1]:
            unc = 24 * np.hypot(cycle * r.dp, r["dt"])
            prof = (
                gaussian_filter1d(template, unc / (grid[1] - grid[0]))
                if blurred
                else template
            )
            integ = cumulative_trapezoid(prof, grid, initial=0)
            temp = (
                np.interp(u + cad / 2, grid, integ)
                - np.interp(u - cad / 2, grid, integ)
            ) / cad
            temp -= np.polyval(np.polyfit(u, temp, 1), u)
            wt = (temp @ temp) / sig**2
            if wt > 0:
                a.append([s, cycle, cad, unc, blurred, -temp @ b / (temp @ temp), wt])
    return a


if __name__ == "__main__":
    r = pd.read_csv(R / "models.csv").query('sample=="mix"').iloc[0]
    rows = []
    for s in [14, 15, 26, 40, 41, 53, 54, 55, 74, 75, 80, 81, 82]:
        try:
            rows.extend(test(s, r))
        except Exception as e:
            print(s, str(e))
    f = pd.DataFrame(rows, columns="s n cadence unc blur dep w".split())
    f.to_csv(R / "tess.csv", index=False)
    for l, v in f.groupby("blur"):
        for name, g in [
            ("all", v),
            ("spoc", v[v.s.isin([74, 75, 80, 82])]),
            ("ffi", v[~v.s.isin([74, 75, 80, 82])]),
        ]:
            dep = np.average(g.dep, weights=g.w)
            err = max(
                1, np.sqrt((g.w * (g.dep - dep) ** 2).sum() / (len(g) - 1))
            ) / np.sqrt(g.w.sum())
            print(l, name, len(g), g.s.unique(), round(dep, 1), round(err, 1))
