"""Transfer the first FEROS wavelength scale to both native detector extractions."""

import io
import tarfile

import numpy as np
from astropy.io import fits
from numpy.polynomial import Polynomial
from scipy.interpolate import CubicSpline
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
from scipy.signal import find_peaks

from feros import C, mad
from feros_fetch import ANCILLARY, raw


def products(f):
    # Stream selected members without unpacking archive paths.
    keys = ["1041", "1042", "1051", "1083", "1084"]
    with tarfile.open(raw / (f + ".tgz")) as tar:
        return {
            m.name.split(".")[-2]: fits.open(io.BytesIO(tar.extractfile(m).read()))
            for m in tar
            if m.isfile() and m.name.endswith(".fits") and m.name.split(".")[-2] in keys
        }


def grid(native, rebinned):
    # Map detector pixels to indices of the first exposure's own rebinned order.
    # No template or second-visit information enters the mapping.
    y = rebinned.data.astype(float)
    h = rebinned.header
    x = np.arange(4096)
    a = native - median_filter(native, 17)
    b = CubicSpline(np.arange(len(y)), y - median_filter(y, 17), extrapolate=False)
    # Coarse quadratic for the FEROS dispersion, then local correlations and
    # robust polynomial refinement, retaining central 80% of each order.
    pred = (x + 148 - 0.000038 * (x - 2230) ** 2) * (len(y) - 1) / 4095
    for offsets in [np.arange(-70, 71), np.linspace(-4, 4, 41), np.linspace(-1, 1, 41)]:
        points = []
        for i in range(240, 3900, 80):
            sl = slice(i - 40, i + 40)
            z = b(pred[sl] + offsets[:, None])
            c = z @ a[sl] / (np.linalg.norm(a[sl]) * np.linalg.norm(z, axis=1))
            k = np.argmax(c)
            if k == 0 or k == len(c) - 1 or c[k] < 0.34:
                continue
            frac = 0.5 * (c[k - 1] - c[k + 1]) / (c[k - 1] + c[k + 1] - 2 * c[k])
            points.append([i, offsets[k] + frac * (offsets[1] - offsets[0])])
        i, delta = np.array(points).T
        keep = np.ones(len(i), bool)
        for _ in range(5):
            fit = Polynomial.fit(i[keep], delta[keep], 4)
            res = delta - fit(i)
            keep = abs(res) < max(0.12, 4 * mad(res[keep]))
        pred += fit(x)
    assert keep.sum() > 32 and np.min(np.diff(pred)) > 0
    wave = h["CRVAL1"] + h["CDELT1"] * (1 + pred - h["CRPIX1"])
    return C * np.log(wave), mad(res[keep])


def center(y, i):
    idx = i + np.arange(-5, 6)

    f = y[idx]
    if not 2000 < max(f) < 100000:
        return None
    f = f / max(f)

    def func(p):
        pos, w, amp, z = p
        return amp * np.exp(-0.5 * ((idx - i - pos) / w) ** 2) + z - f

    res = least_squares(func, [0, 1, 1, 0])
    pos, w = res.x[:2]
    if abs(pos) > 1.5 or not 0.65 < w < 2 or np.std(res.fun) > 0.06:
        return None
    return pos


def lamps(a, b, x):
    # Simultaneous ThAr+Ne on the separate fiber in native detector pixels.
    # Avoid very bright peaks, blends and broad features. Use identical
    # velocity conversion for both epochs near the object trace.
    peaks = find_peaks(a, height=2000)[0]
    out = []
    for i in peaks:
        if not 410 <= i < 3686 or min(abs(peaks[peaks != i] - i), default=100) < 10:
            continue
        p, q = center(a, i), center(b, i)
        if p is not None and q is not None:
            out.append([np.exp(x[i] / C), (q - p) * (x[i + 1] - x[i - 1]) / 2])
    return out


def extract(d):
    first, second = [products(f) for f in ANCILLARY]
    for fs, r in zip([first, second], d.itertuples()):
        for key in fs:
            h = fs[key][0].header
            assert abs(h["ESO DRS BARYCORR"] * 1000 - r.header_mps) < 0.01
            assert h["ESO PRO REC1 FIBRE NO"] == (2 if key in ("1042", "1084") else 1)
    v0 = C * np.log1p(d.header_mps.iloc[0] / C)
    shifts = C * np.log1p(d.astropy_mps.to_numpy() / C) - v0
    lamp = []
    spectra = []
    for j in range(10, 25):
        native = first["1041"][0].data[j - 1].astype(float)
        x, err = grid(native, first["1083"][j])
        fibers = [fs["1042"][0].data[j - 1].astype(float) for fs in [first, second]]
        lamp.extend([[j, *row] for row in lamps(*fibers, x)])
        flux = {
            mode: np.stack(
                [fs[mode][0].data[j - 1].astype(float) for fs in [first, second]]
            )
            for mode in ["1051", "1041"]
        }
        spectra.append((j, x, err, flux, shifts))
    return spectra, np.array(lamp), [fs["1084"][0] for fs in [first, second]]


def lamp_frame(archives, limits):
    # This frame test uses the independently rebinned SKY fiber. It is
    # distinct from the native pixel motion used for the drift diagnostic.
    w = np.arange(*limits, 0.03)
    v = []
    for a in archives:
        h = a.header
        assert h["ESO PRO REC1 WLC QC FIB2 NLINSEL"] > 700
        x = h["CRVAL1"] + h["CDELT1"] * (1 + np.arange(len(a.data)) - h["CRPIX1"])
        v.append(np.interp(w, x, a.data))
    a, b = v
    shifts = []
    for j in find_peaks(a, height=2000)[0]:
        if j < 10 or j > len(a) - 10 or max(a[j], b[j]) > 100000:
            continue
        u = np.arange(-5, 6)
        pos = [np.average(u, weights=z[j + u] - z[j + u].min()) for z in (a, b)]
        shifts.append((pos[1] - pos[0]) * 0.03 / w[j] * C)
    return np.median(shifts)
