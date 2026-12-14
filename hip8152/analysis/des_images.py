"""Test distinct candidate locations on DES DR2 coadds at the DR4 reference epoch."""

import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from independent_flux import raw
from scipy.ndimage import maximum_filter, shift
from scipy.signal import fftconvolve

BASE = "DES0145-1832"
RA, DEC = 26.209202194235456, -18.401445887520197
BANDS = "giY"
SITES = [(4, 2), (-4, -24)]
MAG_T = 9.45661 - 2.5 * np.log10(187.1e-6 / (1 - 187.1e-6))
SCALE = 0.263


def offsets(ra, dec):
    return (ra - RA) * 3600 * np.cos(np.deg2rad(DEC)), (dec - DEC) * 3600


def catalog():
    with fits.open(raw / (BASE + "_dr2_main.fits")) as f:
        d = f[1].data
        e, n = offsets(d["RA"], d["DEC"])
        star = np.hypot(e + 48.34, n + 47.29).argmin()
        assert np.hypot(e[star] + 48.34, n[star] + 47.29) < 0.5
        assert d["FLAGS_I"][star] == 0 and d["IMAFLAGS_ISO_I"][star] == 0
        return {
            "ra": d["RA"][star],
            "dec": d["DEC"][star],
            "mags": {k: d["MAG_AUTO_" + k.upper()][star] for k in BANDS},
            "counts": [int(sum(np.hypot(e - u, n - v) < 2)) for u, v in SITES],
        }


def images(band, ref):
    with fits.open(raw / (BASE + "_r4920p01_" + band + ".fits.fz")) as f:
        h = f["SCI"].header
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            w = WCS(h)
        assert h["BAND"] == band and h["MAGZERO"] == 30
        x, y = np.rint(w.world_to_pixel_values(RA, DEC)).astype(int)
        crop = np.s_[y - 288 : y + 289, x - 288 : x + 289]
        im, mask, weight = [
            f[key].section[crop].astype(float) for key in ["SCI", "MSK", "WGT"]
        ]
        valid = np.isfinite(im + weight) & (mask == 0) & (weight > 0)
        iy, ix = np.indices(im.shape)
        e, n = offsets(*w.pixel_to_world_values(ix + x - 288, iy + y - 288))
        sx, sy = np.rint(w.world_to_pixel_values(ref["ra"], ref["dec"])).astype(int)
        stamp = np.s_[sy - 8 : sy + 9, sx - 8 : sx + 9]
        assert not f["MSK"].section[stamp].any()
        p = f["SCI"].section[stamp].astype(float)
        py, px = np.indices(p.shape) - 8
        p -= np.median(p[np.hypot(px, py) > 7])
        zp = h["MAGZERO"]
        magnitude = zp - 2.5 * np.log10(p.sum())
        return im, valid, e, n, p / p.sum(), magnitude


def kernel(p):
    y, x = np.indices(p.shape) - 8
    design = np.stack([p, np.ones_like(p), x, y, x * x, y * y, x * y], axis=-1)
    return np.linalg.pinv(design.reshape(-1, 7))[0].reshape(p.shape)


def test(band, ref):
    im, valid, e, n, p, magnitude = images(band, ref)
    filt = kernel(p)
    flux = fftconvolve(np.where(valid, im, 0.0), filt[::-1, ::-1], mode="same")
    usable = maximum_filter((~valid).astype(int), size=p.shape) == 0
    radius = np.hypot(e, n)
    rng = np.random.default_rng(8152)
    rows = []
    for idx, (u, v) in enumerate(SITES):
        sep = np.hypot(u, v)
        dist = np.hypot(e - u, n - v)
        zone = dist <= 2
        test = zone & usable
        controls = usable & (abs(radius - sep) <= 2) & (dist > 3)
        meta = {
            "band": band,
            "east": u,
            "north": v,
            "core_masked": 1 - valid[radius < 1].mean(),
            "grid": int(zone.sum()),
            "usable": int(test.sum()),
            "center_usable": bool(usable.flat[dist.argmin()]),
            "catalog": ref["counts"][idx],
            "template_delta_mag": magnitude - ref["mags"][band],
            "controls": controls.sum(),
        }
        if test.sum() == 0 or controls.sum() < 100:
            rows.append(meta)
            continue
        base = np.median(flux[controls])
        sd = 1.4826 * np.median(abs(flux[controls] - base))
        residual = flux[test] - base
        meta.update(
            max_sigma=residual.max() / sd,
            scatter=sd,
            central_sigma=(flux.flat[dist.argmin()] - base) / sd
            if meta["center_usable"]
            else np.nan,
        )
        # Linear PSF fit, fixed control region. Inject a star into the local pixels at a random subpixel offset.
        nsim = 1000
        background = rng.choice(residual, nsim)
        responses = np.array(
            [
                np.sum(filt * shift(p, d, order=3))
                for d in rng.uniform(-0.5, 0.5, (nsim, 2))
            ]
        )
        for color in range(3):
            amp = 10 ** (0.4 * (30 - MAG_T - color))
            rows.append(
                dict(
                    **meta,
                    band_minus_T=color,
                    mag=MAG_T + color,
                    injections=nsim,
                    recovered=int(sum(background + responses * amp > 5 * sd)),
                )
            )
    return rows


def analyze():
    ref = catalog()
    return pd.DataFrame(row for k in BANDS for row in test(k, ref))


if __name__ == "__main__":
    d = analyze()
    print(d.round(4).to_string(index=False))
    d.to_csv("des_recovery.csv", index=False, float_format="%.9g")
