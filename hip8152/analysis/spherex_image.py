"""Independent SPHEREx cutouts at the frozen optical ephemeris of HIP 8152 d."""

import warnings
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from independent_flux import H
from scipy.ndimage import map_coordinates
from spherex_fetch import MAPS, catalog, map_key, raw, selected

# SPHEREx Explanatory Supplement v2.1 pp. 31–34 and 45.
WARNING = sum(
    1 << k
    for k in (0, 1, 2, 6, 7, 9, 10, 11, 15, 17, 20, 22, 23, 24, 25, 26, 27, 28, 29)
)
DEPTH = 187e-6


@lru_cache(maxsize=3)
def maps(band):
    paths = [raw / map_key(key, band).split("/")[-1] for key in MAPS]
    return tuple(
        fits.getdata(paths[i], k) for i, k in [(0, "CWAVE"), (0, "CBAND"), (1, "IMAGE")]
    )


def center(h):
    # Gaia DR4 position at 2017.5 propagated linearly, parallax <0.002 pixel.
    dt = (h["MJD-AVG"] - 51544.5) / 365.25 + 2000 - 2017.5
    dec = -18.401445887520197
    ra = 26.209202194235456 - dt * 87.1876263 / 3.6e6 / np.cos(np.deg2rad(dec))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        x, y = WCS(h).world_to_pixel_values(ra, dec - dt * 110.7288510 / 3.6e6)
    return float(x), float(y)


def solve(image, err, model, dx, dy, use):
    # A fixed PSF, two position derivatives and a local constant.
    design = np.column_stack([a[use] for a in (model, dx, dy, np.ones_like(model))])
    op = np.linalg.pinv(design / err[use, None]) / err[use]
    coef = op @ image[use]
    return coef[0], np.linalg.norm(op[0]), np.hypot(*coef[1:3]) / abs(coef[0])


def measure(row):
    with fits.open(raw / row.uri.split("/")[-1]) as f:
        h = f["IMAGE"].header
        assert h["TIMESYS"] == "UTC" and abs(h["MJD-AVG"] - row.mjd) * 86400 < 0.05
        assert h["DETECTOR"] == row.band and h["OBSID"] == row.obs_id
        x, y = center(h)
        iy, ix = np.indices(f["IMAGE"].shape)
        ox, oy = [1 - int(h[k]) for k in ["CRPIX1A", "CRPIX2A"]]
        X, Y = x + ox, y + oy
        assert 0 <= ox and 0 <= oy and ix.max() + ox < 2040 and iy.max() + oy < 2040
        wave, width, area = maps(row.band)
        w, bw = [
            map_coordinates(a, [[Y], [X]], order=1, mode="nearest")[0]
            for a in [wave, width]
        ]
        # arcsec² -> steradians and MJy -> mJy
        conv = area[iy + oy, ix + ox].astype(float) * 1e9 * (np.pi / 648000) ** 2
        im = f["IMAGE"].data * conv
        var = f["VARIANCE"].data * conv**2
        flags = f["FLAGS"].data
        r = np.hypot(iy - y, ix - x)
        core = r <= 2.5
        bad = (flags & WARNING) != 0
        good = (~bad) & np.isfinite(im + var) & (var > 0)
        bits = np.bitwise_or.reduce(flags[core], initial=0)
        edge = min(x + 0.5, y + 0.5, ix.max() + 0.5 - x, iy.max() + 0.5 - y)
        clean = edge >= 2.5 and good[core].all() and core.any()
        result = {
            "obs_id": row.obs_id,
            "band": row.band,
            "epoch": row.epoch,
            "date": row.date,
            "dt": row.dt,
            "other": row.other,
            "hit": row.hit,
            "wave_um": w,
            "width_um": bw,
            "edge_px": edge,
            "bad_bits": bits & WARNING,
            "overflow": bool(bits & 2),
            "clean": clean,
        }
        if not clean:
            return result
        # Render the nearest local oversampled effective PSF as in the IRSA tutorial.
        t = f["EPSF"].data
        assert f["EPSF"].header["OVSMPX"] == f["EPSF"].header["OVSMPY"] == 5
        grid = t["EPSF"][np.argmin(np.hypot(t["XCENTER"] - X, t["YCENTER"] - Y))]
        assert grid.shape == (33, 33)

        def render(u, v):
            p = map_coordinates(grid, [16 + 5 * (iy - v), 16 + 5 * (ix - u)], order=3)
            return p / p.sum()

        p = render(x, y)
        step = 0.01
        dx = (render(x + step, y) - render(x - step, y)) / (2 * step)
        dy = (render(x, y + step) - render(x, y - step)) / (2 * step)
        use = (r < 4.5) & good
        bg = (r >= 5) & (r <= 10) & good
        assert bg.sum() > 30 and use.sum() > 15
        err = np.sqrt(np.maximum(var, 0))

        def flux(image):
            psf, sigma, shift = solve(image, err, p, dx, dy, use)
            # A separate aperture statistic with a PSF throughput correction.
            ap = (image[core].sum() - np.median(image[bg]) * core.sum()) / p[core].sum()
            return psf, sigma, shift, ap

        psf, sigma, shift, ap = flux(im)
        # Remove the PSF from observed pixels and run both estimators again.
        sim, _, _, sap = flux(im - DEPTH * psf * p)
        result.update(
            psf=psf,
            formal_ppm=1e6 * sigma / psf,
            shift_px=shift,
            ap=ap,
            sim_psf=sim,
            sim_ap=sap,
        )
        return result


def extract():
    d = pd.DataFrame(measure(row) for row in selected(catalog()).itertuples())
    d["control"] = d.clean & ~d.other & (abs(d.dt) > H / 2 + 0.25)
    return d


if __name__ == "__main__":
    d = extract()
    d.to_csv("sp_local.csv", index=False)
    print(d[d.hit].round(6).to_string(index=False))
    print(d.groupby("band")[["hit", "other", "clean", "control", "overflow"]].sum())
