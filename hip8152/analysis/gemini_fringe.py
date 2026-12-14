"""Fringe test on Gemini speckle power. Complex image coordinates x + i*y."""

from pathlib import Path

import numpy as np
import pandas as pd
from gemini_pair import LEVELS, RED, align, frame, scatter
from scipy.fft import fftshift, ifft2, ifftshift
from scipy.ndimage import gaussian_filter, maximum_filter

Y, X = np.indices((256, 256)) - 128
Q = np.hypot(X, Y)
GRID = X + 1j * Y
SIZE = {832: 0.010953, 562: 0.009919}
STARS = {
    "TOI245": [1255, 1256, 1257],
    "TOI697": [1428, 1429, 1430, 1431],
    "TOI894": [1442, 1443, 1444, 1445],
    "TOI262": [1367, 1368, 1369],
    "HR0547": [1357],
    "HR0497": [1358],
    "HIP_odd": [1353, 1355],
    "HIP_even": [1352, 1354, 1356],
}


def load(ids, band):
    camera = "r" if band == 832 else "b"
    arr = []
    for i in ids:
        with np.load(Path("raw") / f"N20191015A{i}{camera}.fits.npz") as data:
            arr.append(data["ps"])
    return fftshift(np.mean(arr, axis=0))


def normalize(power):
    ix = np.rint(Q).astype(int)
    radial = np.bincount(ix.ravel(), power.ravel()) / np.bincount(ix.ravel())
    sm = np.interp(Q, np.arange(len(radial)), radial)
    noise = np.median(power[Q > 128])
    # Suppress axes, low frequencies and high-frequency noise.
    mask = (Q > 12) & (Q < 87) & (abs(X) > 2) & (abs(Y) > 2)
    visibility = np.clip(1 - noise / sm, 0, 1)
    return power / sm - 1, visibility, mask * visibility


def transform(res, weight):
    # High-pass the normalized spectrum to reject smooth anisotropy.
    detail = res - gaussian_filter(res, 2)
    return fftshift(ifft2(ifftshift(detail * weight))).real * weight.size / weight.sum()


def detector(z, band):
    return 1j * (z if band == 832 else z.conjugate())


def axis_distance(a, b):
    return np.minimum(abs(a - b), abs(a + b))


def around(z, scale):
    # Use one representative of each symmetric pair.
    loc = GRID * scale
    shell = abs(abs(loc) - abs(z)) <= 0.05
    indices = np.flatnonzero(shell)
    points = loc.flat[indices]
    turns = z * np.exp(1j * np.deg2rad(np.arange(1, 180)))
    centers = np.r_[z, turns[axis_distance(z, turns) > 0.1]]
    y, x = np.nonzero(abs(points[None, :] - centers[:, None]) <= 0.05)
    return indices[x], np.flatnonzero(np.diff(y, prepend=-1))


def rank(a, index):
    pixels, starts = index
    values = np.maximum.reduceat(a.flat[pixels], starts)
    return np.mean(values >= values[0] - 1e-12)


def measure(a, z, scale):
    index = around(z, scale)
    coords = GRID * scale
    region = abs(abs(coords) - abs(z)) <= 0.05
    i = np.where(abs(coords - z) <= 0.05, a, -np.inf).argmax()
    loc = coords.flat[i]
    score = (a.flat[i] - np.median(a[region])) / scatter(a[region])
    is_max = a.flat[i] == maximum_filter(a, 3).flat[i]
    return {
        "pred_dx": z.real / scale,
        "pred_dy": z.imag / scale,
        "peak_dx": GRID.flat[i].real,
        "peak_dy": GRID.flat[i].imag,
        "distance_arcsec": abs(loc - z),
        "score": score,
        "local_max": is_max,
        "rotation_tail": rank(a, index),
    }


def expected(name, band):
    if name == "TOI697" and band == 562:
        return None
    if name == "TOI245" and band == 562:
        # No unique blue reconstruction peak. Use Table 1 separately.
        return 0.990j * np.exp(1j * np.deg2rad(109.1))
    if name in ("TOI245", "TOI697", "TOI894"):
        im, xy, _ = frame(int(name[3:]), band)
        return xy.flat[np.where(abs(xy) > 0.25, im, -np.inf).argmax()]
    return RED if band == 832 else align()[1]


def simulations(parts, z, scale):
    results = np.zeros((len(LEVELS), 2), int)
    joint = np.zeros(len(LEVELS), int)
    for theta in np.arange(0, 180, 5):
        w = z * np.exp(1j * np.deg2rad(theta))
        index = around(w, scale)
        phase = (X * w.real + Y * w.imag) / (scale * 256)
        fringe = 2 * np.cos(2 * np.pi * phase)
        recovered = []
        for j, (a, visibility, weight) in enumerate(parts):
            # First-order binary modulation of the estimated stellar power.
            response = transform(visibility * fringe, weight)
            found = []
            pixels, starts = index
            local = pixels[: starts[1]]
            for ppm in LEVELS:
                sim = a + response * (ppm * 1e-6)
                i = local[sim.flat[local].argmax()]
                y, x = np.unravel_index(i, sim.shape)
                peak = sim.flat[i] >= sim[y - 1 : y + 2, x - 1 : x + 2].max()
                found.append(peak and rank(sim, index) <= 0.01)
            results[:, j] += found
            recovered.append(found)
        joint += np.logical_and(*recovered)
    return [
        {"flux_ppm": level, "odd": r[0], "even": r[1], "joint": both, "trials": 36}
        for level, r, both in zip(LEVELS, results, joint)
    ]


def run():
    rows = []
    recovery = []
    for band, scale in SIZE.items():
        parts = []
        for name, ids in STARS.items():
            pt = expected(name, band)
            if pt is None:
                continue
            z = detector(pt, band)
            res, vis, weight = normalize(load(ids, band))
            a = transform(res, weight)
            rows.append(
                dict(star=name, band_nm=band, cubes=len(ids), **measure(a, z, scale))
            )
            if name.startswith("HIP"):
                parts.append((a, vis, weight))
        for row in simulations(parts, detector(expected("HIP", band), band), scale):
            recovery.append(dict(band_nm=band, **row))
    return pd.DataFrame(rows), pd.DataFrame(recovery)


if __name__ == "__main__":
    for name, df in zip(["fringe", "fringe_recovery"], run()):
        print(df.round(4).to_string(index=False))
        df.to_csv("gem_" + name + ".csv", index=False, float_format="%.9g")
