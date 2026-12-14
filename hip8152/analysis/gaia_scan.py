"""Two disjoint Gaia image stacks and a group-wise orientation randomization."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, map_coordinates

from gaia_windows import official, windows

RADII = np.array([150, 225, 300, 375, 450, 525])
ANGLES = np.arange(0, 360, 15)
LEVELS = [187, 500, 1000, 3000, 10000]
OFFSET = np.stack([np.sin(np.deg2rad(ANGLES)), np.cos(np.deg2rad(ANGLES))], axis=1)
SKY = (RADII[:, None, None] * OFFSET[None, :, :]).reshape(-1, 2)
PATCH = np.indices((13, 7)).reshape(2, -1).T - [6, 3]


def predictor(d, g):
    # Each pixel gets its own smooth function of primary subpixel location.
    # No held-out observing group enters its own fitted model.
    u, v = np.stack(d["sub"]).T * 2
    Z = np.column_stack(
        [
            np.ones(len(d)),
            u,
            v,
            u * v,
            u**2,
            v**2,
            u**3,
            v**3,
            u**2 * v,
            u * v**2,
            *[
                pd.get_dummies(d[k], dtype=float).to_numpy()
                for k in ("row", "j", "gate")
            ],
        ]
    )
    reg = np.diag([0] + [0.5] * 9 + [8] * (Z.shape[1] - 10))
    matrix = np.eye(len(d))
    for k in np.unique(g):
        hold = g == k
        x = Z[~hold]
        matrix[np.ix_(hold, ~hold)] = -Z[hold] @ np.linalg.solve(x.T @ x + reg, x.T)
    return matrix


def grid(d):
    c = np.stack(d.center)
    return np.rint(c).astype(int)[:, None, :] + PATCH


def pixels(d):
    where = grid(d)
    return np.stack(d.x)[np.arange(len(d))[:, None], where[:, :, 0], where[:, :, 1]]


def psf(d):
    # Empirical, pixel-integrated PSF on a 1/8 sample grid. Use another
    # observing group for the kernel and keep it fixed in injection tests.
    xy = (
        np.indices((18, 12)).reshape(2, -1).T[None, :, :]
        - np.stack(d.center)[:, None, :]
    )
    bins = np.rint(8 * xy).astype(int) + 112
    assert bins.min() >= 0 and bins.max() < 225
    index = tuple(bins.transpose(2, 0, 1))
    sums = np.zeros((225, 225))
    counts = np.zeros_like(sums)
    np.add.at(sums, index, np.stack(d.x).reshape(len(d), -1))
    np.add.at(counts, index, 1)
    z = gaussian_filter(sums, 1.35) / np.maximum(gaussian_filter(counts, 1.35), 0.1)
    return np.maximum(z, 0)


def signals(d, g, sky):
    pos = grid(d) - np.stack(d.center)[:, None, :]
    # Sky displacements are transformed for each individual CCD.
    shifts = np.stack(d["T"]) @ sky.T
    out = np.zeros((len(d), len(PATCH), len(sky)))
    for k in np.unique(g):
        subset = g == k
        kernel = psf(d[~subset])
        xy = pos[subset, :, :, None] - shifts[subset, None, :, :]
        out[subset] = map_coordinates(
            kernel, 8 * xy.transpose(2, 0, 1, 3) + 112, order=1
        )
    return out


def compute(d, sky, rotations, rng):
    d = d.reset_index(drop=True)
    g = d.group.to_numpy()
    group = np.unique(g)
    image = pixels(d)
    model = predictor(d, g)
    residual = model @ image
    scale = 1.4826 * np.median(abs(residual - np.median(residual, axis=0)), axis=0)
    # Allow partial window coverage. A constant background is fitted in
    # each patch. Downweight large groups to cap the influence of repeats.
    weight = 1 / np.maximum(scale, 1e-6) ** 2
    templates = signals(d, g, sky)
    offset = np.einsum("p,nph->nh", weight, templates) / weight.sum()
    kernel = templates - offset[:, None, :]
    inv = np.sqrt(np.array([np.sum(g == j) for j in g]))
    w = weight[None, :, None] * kernel / inv[:, None, None]
    den = np.einsum("nph,nph->nh", kernel, w)
    num = np.einsum("nph,np->nh", w, residual)
    # Inject relative to the measured primary. The response of the fitted
    # subtraction is included for every injected location. Normalization,
    # geometry, PSF and noise weights are held fixed.
    response = (model @ templates.reshape(len(d), -1)).reshape(templates.shape)
    transfer = w.reshape(-1, len(sky)).T @ response.reshape(-1, len(sky))
    n = len(ANGLES)
    assert len(sky) % n == 0
    indices = np.arange(len(sky)).reshape(-1, n)
    a = np.zeros((rotations + 1, len(sky)))
    b = np.zeros_like(a)
    for j in group:
        turn = np.r_[0, rng.integers(n, size=rotations)]
        idx = (
            indices[None, :, :] // n * n
            + (indices[None, :, :] + turn[:, None, None]) % n
        ).reshape(len(turn), -1)
        a += num[g == j].sum(axis=0)[idx]
        b += den[g == j].sum(axis=0)[idx]
    z = a / np.sqrt(np.maximum(b, 1e-20))
    # Equalize the empirical null spread of different radii within each half.
    null = z[1:].reshape(rotations, -1, n)
    mu = np.repeat(null.mean(axis=(0, 2)), n)
    sd = np.repeat(null.std(axis=(0, 2)), n)
    return (z - mu) / sd, transfer / (sd * np.sqrt(np.maximum(b[0], 1e-20)))[:, None]


def evaluate(d, sky, rotations=1999):
    rng = np.random.default_rng(8152)
    parts = [compute(half, sky, rotations, rng) for _, half in d.groupby("half")]
    score = np.stack([p[0] for p in parts])
    effect = np.stack([p[1] for p in parts])
    weak = score.min(axis=0)
    null = weak[1:].max(axis=1)
    cutoff = np.quantile(null, 0.99, method="higher")
    return score[:, 0], effect, null, cutoff


def sweep(d, levels=LEVELS):
    score, effect, null, cutoff = evaluate(d, SKY)
    peaks = []
    recovery = []
    for r, radius in enumerate(RADII):
        region = np.arange(len(ANGLES)) + r * len(ANGLES)
        peak = region[score[:, region].min(axis=0).argmax()]
        value = score[:, peak].min()
        peaks.append(
            {
                "radius_mas": radius,
                "angle_deg": ANGLES[peak % len(ANGLES)],
                "half_A": score[0, peak],
                "half_B": score[1, peak],
                "score": value,
                "threshold": cutoff,
                "tail": (1 + (null >= value).sum()) / (1 + len(null)),
            }
        )
        for level in levels:
            sim = (score[:, :, None] + level * 1e-6 * effect[:, :, region]).min(axis=0)
            index = sim.argmax(axis=0)
            dist = np.linalg.norm(SKY[index] - SKY[region], axis=1)
            recovered = (sim.max(axis=0) > cutoff) & (dist <= 100)
            recovery.append(
                {
                    "radius_mas": radius,
                    "flux_ppm": level,
                    "trials": len(region),
                    "recovered": recovered.sum(),
                }
            )
    return pd.DataFrame(peaks), pd.DataFrame(recovery)


if __name__ == "__main__":
    d, info = windows()
    peaks, recovery = sweep(d)
    for name, frame in [
        ("geometry", pd.DataFrame([info])),
        ("peaks", peaks),
        ("recovery", recovery),
        ("official", official()),
    ]:
        print(name, frame.round(4).to_string(index=False))
        frame.to_csv("scan_" + name + ".csv", index=False, float_format="%.8g")
