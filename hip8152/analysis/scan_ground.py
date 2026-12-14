"""Check ground images over whole annuli. No unverified position angle rotation."""

import numpy as np
import pandas as pd
from astropy.io import fits
from retrieve import raw
from scipy.ndimage import maximum_filter
from scipy.signal import fftconvolve

from gaia_windows import official


def rings():
    region = official().iloc[0]
    return np.hypot(region.east_mean, region.north_mean) * 0.001, np.hypot(
        region.peak_east, region.peak_north
    ) * 0.001


def speckle():
    cameras = [
        ("WIYN", "61252.fits", "61272.dat"),
        ("WIYN", "61253.fits", "61273.extra"),
        ("Gemini North", "79274.fits", "79275.dat"),
    ]
    for name, filename, contrast in cameras:
        im, h = fits.getdata(raw / filename, header=True)
        limits = np.loadtxt(
            [
                s
                for s in (raw / contrast).read_text().splitlines()
                if not s.startswith("#") and len(s.split()) == 4
            ]
        )
        y0, x0 = np.unravel_index(np.argmax(im), im.shape)
        y, x = np.indices(im.shape)
        r = np.hypot(y - y0, x - x0) * h["PIXSCL"]
        for center in rings():
            lo, hi, _, mag = limits[(limits[:, 0] <= center) & (limits[:, 1] > center)][
                0
            ]
            ann = (r >= lo) & (r < hi)
            py, px = np.unravel_index(np.where(ann, im, -np.inf).argmax(), im.shape)
            peak = im[py, px] / im.max()
            opposite = im[2 * y0 - py, 2 * x0 - px] / im.max()
            limit = 10 ** (-0.4 * mag)
            yield {
                "instrument": name,
                "filter_nm": h["FILTER"],
                "radius_arcsec": center,
                "inner": lo,
                "outer": hi,
                "delta_mag": mag,
                "limit_ppm": limit * 1e6,
                "largest_pixel_ppm": peak * 1e6,
                "dx": px - x0,
                "dy": py - y0,
                "opposite_pixel_ppm": opposite * 1e6,
            }


def palomar():
    a = fits.getdata(raw / "6124.fits").astype(float)
    y0, x0 = np.unravel_index(a.argmax(), a.shape)
    assert (y0, x0) == (662, 662)
    y, x = np.indices((161, 161)) - 80
    r = np.hypot(y, x) * 0.025
    image = a[y0 - 80 : y0 + 81, x0 - 80 : x0 + 81]
    core = image[70:91, 70:91].copy()
    core -= np.median(core[np.hypot(*np.indices(core.shape) - 10) > 9])
    # Subtract median halo in annuli then convolve with a unit-response kernel.
    rad = np.arange(0.05, 2, 0.025)
    halo = np.array([np.median(image[abs(r - k) <= 0.0125]) for k in rad])
    img = image - np.interp(r, rad, halo)
    filt = core - core.mean()
    filt /= np.sum(filt**2)
    z = fftconvolve(img, filt[::-1, ::-1], mode="same")
    for center in rings():
        ann = abs(r - center) <= 0.075
        sel = z[ann]
        med = np.median(sel)
        sd = 1.4826 * np.median(abs(sel - med))
        peak = (sel.max() - med) / sd
        maxima = (z == maximum_filter(z, size=5)) & ann & (z > med + 5 * sd)
        yield {
            "radius_arcsec": center,
            "scatter_ppm": sd * 1e6,
            "highest_score": peak,
            "peaks_above_5": maxima.sum(),
            "offsets_xy": " ".join(
                f"({x[i, j]},{y[i, j]})" for i, j in zip(*np.where(maxima))
            ),
        }


if __name__ == "__main__":
    for name, func in [("speckle", speckle), ("palomar", palomar)]:
        d = pd.DataFrame(func())
        print(d.round(4).to_string(index=False))
        d.to_csv("scan_" + name + ".csv", index=False, float_format="%.8g")
