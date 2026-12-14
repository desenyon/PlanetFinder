"""Local source recovery in two public Roman commissioning exposures."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter

SID = 2080067440445173760


def filt(d):
    return gaussian_filter(d, 0.6) - gaussian_filter(d, 1.7)


def setup(tag):
    d = np.load("raw/" + tag + ".npz")
    im = d["d"].astype(float)
    dq = d["dq"]
    img = np.where(np.isfinite(im), im, 1400.0)
    vals = pd.read_csv("raw/" + tag + ".csv")
    target = vals[vals.source_id == SID].iloc[0]
    cxy = 100 + np.array([target.x, target.y]) - np.rint([target.x, target.y])
    delta = vals[["x", "y"]].to_numpy() - [target.x, target.y]
    near = np.linalg.norm(delta, axis=1) < 650
    sky = (vals[["ra", "dec"]].to_numpy() - [target.ra, target.dec]) * [
        3600 * np.cos(np.radians(target.dec)),
        3600,
    ]
    jac = np.linalg.lstsq(sky[near], delta[near], rcond=None)[0]
    y, x = np.indices(im.shape)
    rad = np.linalg.norm((np.stack([x, y], axis=2) - cxy) @ np.linalg.inv(jac), axis=2)
    ds = filt(img)
    peaks = maximum_filter(ds, 5) == ds
    limit = np.max(ds[peaks & (rad > 0.4) & (rad < 4.5)])
    print(
        tag,
        "scale",
        np.linalg.norm(np.linalg.inv(jac), axis=1),
        "threshold",
        limit,
        "central invalid",
        np.sum(~np.isfinite(im[rad < 0.3])),
        "total",
        sum((rad < 0.3).ravel()),
    )
    for sid in [2080067440437962496, 2080067440442016896]:
        u = vals[vals.source_id == sid].iloc[0]
        px = cxy + [u.x - target.x, u.y - target.y]
        sel = np.hypot(x - px[0], y - px[1]) < 2
        print(
            tag,
            "neighbor",
            sid,
            "peak",
            ds[sel].max(),
            "separation",
            rad[sel][ds[sel].argmax()],
        )
    z = np.load("raw/" + tag + "_resp.npz")
    # Preserve the measured subpixel sampling of each template.
    stamps = np.pad(z["stamps"], ((0, 0), (4, 4), (4, 4)))
    resp = np.stack([filt(stamp) for stamp in stamps]) * z["flux"]
    return ds, limit, resp, np.stack([z["x"], z["y"]], axis=-1), cxy, jac, dq


def grid(s, angles, dm, setup):
    ds, limit, resp, pos, cxy, jac, dq = setup
    xy = s * np.stack([np.sin(angles), np.cos(angles)], axis=-1) @ jac + cxy
    ij = np.round(xy).astype(int)
    sub = xy - ij
    nearest = np.argmin(np.linalg.norm(sub[:, None, :] - pos, axis=2), axis=1)
    u, v = np.meshgrid(np.arange(-4, 5), np.arange(-4, 5))
    i = ij[:, 1, None, None] + v
    j = ij[:, 0, None, None] + u
    z = ds[i, j]
    r = np.hypot(i - xy[:, 1, None, None], j - xy[:, 0, None, None])
    # Add each template to a separate copy. Both filter kernels are linear.
    base = resp[nearest, 6:15, 6:15]
    stack = z[:, None] + base[:, None] * 10 ** (-0.4 * dm[None, :, None, None])
    peak = stack == maximum_filter(stack, size=(1, 1, 5, 5))
    ok = (dq[i, j] & 3) == 0
    return np.any(
        (stack > limit) & peak & (r[:, None] < 1.55) & ok[:, None], axis=(2, 3)
    )


if __name__ == "__main__":
    b = [setup(tag) for tag in ("WFI11", "WFI02")]
    rows = []
    for s in [0.40, 0.45, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]:
        dm = np.arange(3.0, 10.51, 0.1)
        maps = [grid(s, np.radians(np.arange(360)), dm, a) for a in b]
        either = maps[0] | maps[1]
        both = maps[0] & maps[1]
        for k, c in enumerate(dm):
            rows.append(
                [
                    s,
                    c,
                    maps[0][:, k].mean(),
                    maps[1][:, k].mean(),
                    either[:, k].mean(),
                    both[:, k].mean(),
                ]
            )
    r = pd.DataFrame(rows, columns=["arcsec", "dm", "det11", "det02", "either", "both"])
    print(r.query("both>=.95").groupby("arcsec").dm.max().round(2))
    r.to_csv("roman_grid.csv", index=False)
