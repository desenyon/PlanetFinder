"""Post hoc test of the DR4 mask and opposite lobe with wider detector patches."""

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

from gaia_scan import ANGLES, predictor, psf
from gaia_windows import official, windows


def outer(d, sky, rng):
    d = d.reset_index(drop=True)
    g = d.group.to_numpy()
    patches = np.indices((13, 15)).reshape(2, -1).T - [6, 7]
    c = np.stack(d.center)
    ij = patches + np.rint(c).astype(int)[:, None, :]
    valid = (ij[:, :, 1] >= 0) & (ij[:, :, 1] < 12)
    pos = ij - c[:, None, :]
    image = np.stack(d.x)[
        np.arange(len(d))[:, None], ij[:, :, 0], np.clip(ij[:, :, 1], 0, 11)
    ]
    shifts = np.stack(d["T"]) @ sky.T
    signal = np.zeros((len(d), len(patches), len(sky)))
    for k in np.unique(g):
        subset = g == k
        xy = pos[subset, :, :, None] - shifts[subset, None, :, :]
        signal[subset] = map_coordinates(
            psf(d[~subset]), 8 * xy.transpose(2, 0, 1, 3) + 112, order=1
        )
    resid = np.zeros_like(image)
    weight = np.zeros_like(image)
    for u in np.unique(patches[:, 1]):
        cols = patches[:, 1] == u
        good = valid[:, cols][:, 0]
        if np.unique(g[good]).size < 6:
            continue
        select = np.ix_(good, cols)
        sub = d[good]
        error = predictor(sub, g[good]) @ image[select]
        resid[select] = error
        scale = 1.4826 * np.median(abs(error - np.median(error, axis=0)), axis=0)
        weight[select] = 1 / np.maximum(scale, 1e-6) ** 2
    weight /= np.sqrt(np.array([np.sum(g == j) for j in g]))[:, None]
    offset = np.einsum("np,nph->nh", weight, signal) / weight.sum(axis=1)[:, None]
    kernel = signal - offset[:, None, :]
    a = np.einsum("nph,np,np->nh", kernel, weight, resid)
    b = np.einsum("nph,np,nph->nh", kernel, weight, kernel)
    # Equal steps in position angle around each of three preselected directions.
    n = len(ANGLES)
    nums = np.zeros((2000, len(sky)))
    dens = np.zeros_like(nums)
    base = np.arange(len(sky))[None, :]
    for k in np.unique(g):
        shift = np.r_[0, rng.integers(n, size=1999)]
        idx = base // n * n + (base + shift[:, None]) % n
        nums += a[g == k].sum(axis=0)[idx]
        dens += b[g == k].sum(axis=0)[idx]
    z = nums / np.sqrt(np.maximum(dens, 1e-20))
    # Number of visits containing at least one usable window at the tested center.
    loc = shifts + c[:, :, None]
    inside = (loc[:, 0] >= 0) & (loc[:, 0] < 17) & (loc[:, 1] >= 0) & (loc[:, 1] < 11)
    visits = np.array(
        [np.any(inside[d.visit == j], axis=0) for j in d.visit.unique()]
    ).sum(axis=0)
    return z, visits


def check(d):
    info = official().set_index("region")
    origin = info.loc["mask"]
    opp = info.loc["opposite"]
    locations = {
        "mask_center": (origin.east_mean, origin.north_mean),
        "mask_peak": (origin.peak_east, origin.peak_north),
        "opposite_peak": (opp.peak_east, opp.peak_north),
    }
    theta = np.deg2rad(ANGLES)
    points = np.vstack(
        [
            np.array(
                [
                    x * np.cos(theta) + y * np.sin(theta),
                    y * np.cos(theta) - x * np.sin(theta),
                ]
            ).T
            for x, y in locations.values()
        ]
    )
    rng = np.random.default_rng(8152)
    parts = [outer(half, points, rng) for _, half in d.groupby("half")]
    rows = []
    for j, name in enumerate(locations):
        h = j * len(ANGLES)
        entry = {"position": name}
        for side, (z, n) in zip(["A", "B"], parts):
            entry["visits_" + side] = n[h]
            entry["tail_" + side] = (
                (1 + (z[1:, h] >= z[0, h]).sum()) / len(z) if n[h] >= 2 else np.nan
            )
        rows.append(entry)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    d, _ = windows()
    frame = check(d)
    print(frame.to_string(index=False))
    frame.to_csv("scan_outer.csv", index=False)
