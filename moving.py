"""Search TESS Sector 5 cutouts for motion near Sedna's apparent velocity."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter

from inspect_lc import mad


def track(w, t):
    lines = [
        x.split()
        for x in Path("data/sedna.txt")
        .read_text()
        .split("$$SOE")[1]
        .split("$$EOE")[0]
        .splitlines()
        if x.strip()
    ]
    epochs = (
        Time(pd.to_datetime([x[0] for x in lines], format="%Y-%b-%d").values).tdb.jd
        - 2457000
    )
    xy = w.all_world2pix(np.array([x[2:4] for x in lines], float), 0)
    return np.stack([np.interp(t, epochs, a) for a in xy.T], axis=-1)


def stack(field):
    with fits.open("data/" + field + ".zip") as f:
        w = WCS(f[2].header)
        a = f[1].data
        t = a["TIME"] - a["TIMECORR"]
        flux = a["FLUX"].astype("f")
        bg = np.median(flux, axis=(1, 2))
        ok = (
            (a["QUALITY"] == 0)
            & np.isfinite(bg)
            & (bg < np.nanmedian(bg) + 3 * mad(bg))
        )
        t = t[ok]
        r = flux[ok] - bg[ok, None, None]
    nt, n, _ = r.shape
    refimg = np.median(r, axis=0)
    bright = maximum_filter(refimg, size=13) > 2500
    r -= refimg
    r -= gaussian_filter(r, (0, 4, 4))
    # Remove dominant pointing and background modes estimated from other pixels.
    A = r.reshape(nt, -1)
    sigma = np.median(np.abs(A), axis=0) * 1.4826
    B = np.clip(A / sigma, -5, 5)
    u = np.linalg.eigh(B @ B.T)[1][:, -8:]
    A -= u @ (u.T @ A)
    sigma = np.median(np.abs(A), axis=0) * 1.4826
    B = (np.clip(A / sigma, -4, 4) / sigma).reshape(r.shape)
    B = gaussian_filter(B, (0, 0.67, 0.67))
    B /= np.std(B, axis=0)
    good = np.std(B, axis=(1, 2)) < 1.35
    t, B = t[good], B[good]
    path = track(w, t)
    ref = track(w, [1451.5])[0]
    off = path - ref
    print(field, B.shape, ref, path[[0, -1]], flush=True)
    # Sum short blocks before interpolation. Motion within a block is small.
    groups = np.array_split(np.arange(len(t)), 100)
    images = np.stack([B[g].sum(axis=0) for g in groups])
    offsets = np.stack([off[g].mean(axis=0) for g in groups])
    yy, xx = np.mgrid[:n, :n]
    rows = []
    trials = []
    for rate in [
        1,
        0.8,
        1.2,
        0.6,
        1.5,
        0.4,
        1.8,
        2.1,
        -1,
        -0.8,
        -1.2,
        -0.6,
        -1.5,
        -0.4,
        -1.8,
        -2.1,
    ]:
        for cross in [0, -0.1, 0.1, -0.2, 0.2]:
            dx, dy = (offsets @ np.array([[rate, cross], [-cross, rate]])).T
            shifted = np.stack(
                [
                    map_coordinates(img, [yy + y, xx + x], order=1, cval=np.nan)
                    for img, x, y in zip(images, dx, dy)
                ]
            )
            # Veto entire paths intersecting a very bright star or the edge.
            unsafe = np.zeros_like(bright)
            for x, y in zip(dx, dy):
                unsafe |= map_coordinates(bright, [yy + y, xx + x], order=0, cval=1)
            shifted[:, unsafe] = np.nan
            if (~unsafe).sum() < 200:
                continue
            parts = np.array([s.sum(axis=0) for s in np.split(shifted, 2)])
            total = parts.sum(axis=0)

            def norm(z):
                return (z - np.nanmedian(z)) / mad(z)

            z = norm(total)
            z1, z2 = map(norm, parts)
            if rate == 1 and cross == 0:
                np.savez(
                    f"results/{field}_stack.npz",
                    z=z,
                    z1=z1,
                    z2=z2,
                    ref=ref,
                    path=path,
                    time=t,
                )
                if field == "sedna":
                    print("Sedna control", z[46:51, 46:51])
            distance = np.hypot(xx - ref[0], yy - ref[1])
            outside = (distance > 9) & np.isfinite(z)
            if outside.any():
                trials.append(
                    [
                        rate,
                        cross,
                        outside.sum(),
                        np.max(z[outside]),
                        np.max(np.minimum(z1, z2)[outside]),
                    ]
                )
            peaks = np.where((z > 4) & (z1 > 1.5) & (z2 > 1.5))
            for y, x in zip(*peaks):
                ra, dec = w.all_pix2world([[x, y]], 0)[0]
                rows.append(
                    [
                        x,
                        y,
                        ra,
                        dec,
                        rate,
                        cross,
                        z[y, x],
                        z1[y, x],
                        z2[y, x],
                        np.isfinite(z).sum(),
                    ]
                )
    stats = pd.DataFrame(
        trials, columns="scale cross pixels max_score max_weaker_half".split()
    )
    print(
        stats.groupby(stats.scale > 0).agg(
            {"pixels": "sum", "max_score": "max", "max_weaker_half": "max"}
        )
    )
    stats.to_csv(f"results/{field}_trials.csv", index=False)
    df = pd.DataFrame(
        rows, columns="x y ra dec scale cross score first second pixels".split()
    ).sort_values("score", ascending=False)
    print(df.head(10).round(3).to_string(index=False), flush=True)
    df.to_csv(f"results/{field}_peaks.csv", index=False)


if __name__ == "__main__":
    for name in ["sedna", "test"]:
        stack(name)
