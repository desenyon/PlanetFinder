"""Coincidence test in two Keck nights with an empirical PSF injection grid."""

import numpy as np
import pandas as pd
from nirc2_stack import BANDS, SCALE, WIDTH, raw
from scipy.ndimage import map_coordinates, median_filter
from scipy.signal import fftconvolve

RADII = np.arange(7, 128)
ANGLES = np.arange(720) * 2 * np.pi / 720
DXY = RADII[:, None] * np.stack([np.sin(ANGLES), np.cos(ANGLES)])[:, None, :]
SEARCH = (RADII >= 10) & (RADII <= 121)
FLUX = [409, 484, 968, 3000, 10000]
SEP = [0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 0.90, 1.0, 1.15]


def standardize(grid):
    med = np.median(grid, axis=1)
    dev = np.median(abs(grid - med[:, None]), axis=1) * 1.4826
    return (grid - med[:, None]) / median_filter(dev, 5)[:, None]


def prepare(band):
    d = np.load(raw / f"nirc2_{band}.npy")
    return filter_stack(d)


def filter_stack(d):
    core = d[WIDTH - 10 : WIDTH + 11, WIDTH - 10 : WIDTH + 11].copy()
    core -= np.median(core[[0, -1]])
    kernel = core - core.mean()
    kernel /= np.sum(kernel * core)
    # Subtract constant background through the zero-sum kernel.
    filt = fftconvolve(d, kernel[::-1, ::-1], mode="same")
    grid = map_coordinates(filt, WIDTH + DXY, order=1)
    resp = fftconvolve(core, kernel[::-1, ::-1], mode="full")
    np.testing.assert_allclose(resp[20, 20], 1.0)
    return grid, resp, core, kernel


def search(grids):
    z = np.array([standardize(g) for g in grids])
    z = z[:, SEARCH]
    joint = np.minimum(z[0], z[1])
    i, j = np.unravel_index(joint.argmax(), joint.shape)
    vals = np.array(
        [np.minimum(z[0], np.roll(z[1], step, axis=1)).max() for step in range(1, 720)]
    )
    limit = max(4.0, np.quantile(vals, 0.99, method="higher"))
    r = RADII[SEARCH][i]
    row = {
        "separation_as": r * SCALE,
        "detector_angle_deg": j * 0.5,
        "k_score": z[0, i, j],
        "br_score": z[1, i, j],
        "j_score": z[2, i, j],
        "score": joint[i, j],
        "rotations": len(vals),
        "null_median": np.median(vals),
        "null_p99": np.quantile(vals, 0.99, method="higher"),
        "threshold": limit,
        "rank_tail": (1 + sum(vals >= joint[i, j])) / 720,
    }
    return row


def injections(products, limit):
    # Add rotated copies one at a time to each *registered* stack. The linear
    # filter lets us convolve the source once. Refit local annular noise.
    # Position angle is detector angle from +x towards increasing y.
    rows = []
    for sep in SEP:
        r = sep / SCALE
        sub = abs(RADII - r) <= 7
        coords = DXY[:, sub]
        recover = np.zeros((len(FLUX), 3), int)
        for theta in np.arange(24) * 2 * np.pi / 24:
            offset = r * np.array([np.sin(theta), np.cos(theta)])
            delta = coords - offset[:, None, None]
            match = (np.linalg.norm(delta, axis=0) <= 2.5) & SEARCH[sub, None]
            assert match.any()
            maps = []
            for grid, resp, _, _ in products:
                model = map_coordinates(resp, 20 + delta, order=1)
                maps.append(
                    [
                        standardize(grid[sub] + model * (f / (1e6 - f)))[match]
                        for f in FLUX
                    ]
                )
            a, b, c = np.array(maps)
            joint = np.minimum(a, b)
            recover[:, 0] += joint.max(axis=1) > limit
            recover[:, 1] += np.any((joint > limit) & (c > 3), axis=1)
            recover[:, 2] += c.max(axis=1) > 3
        for f, counts in zip(FLUX, recover):
            rows.append(
                {
                    "separation_as": sep,
                    "source_ppm": f,
                    "positions": 24,
                    "two_nights": counts[0],
                    "plus_j": counts[1],
                    "j_only": counts[2],
                }
            )
    return pd.DataFrame(rows)


def run():
    products = [prepare(k) for k in BANDS]
    peak = search([p[0] for p in products])
    print(peak)
    pd.DataFrame([peak]).to_csv("nirc2_peak.csv", index=False, float_format="%.9g")
    recovery = injections(products, peak["threshold"])
    print(
        recovery.pivot(index="separation_as", columns="source_ppm", values="two_nights")
    )
    recovery.to_csv("nirc2_recovery.csv", index=False)


if __name__ == "__main__":
    run()
