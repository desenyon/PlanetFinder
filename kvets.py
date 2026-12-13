"""Measure transits on the individual Kepler cadences, with a separate local baseline per event."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from khunt import R, curves, refs, targets


def kernel(x, h):
    # Smooth trapezoid, half-depth duration h hours. Include the long exposure in quadrature.
    slope = np.hypot(0.17 * h, 0.4904)
    return np.clip(0.5 + (0.5 * h - abs(x)) / slope, 0, 1)


def stack(obs):
    return np.hstack(
        [
            np.array([t, y, np.full(len(t), sig), np.full(len(t), q)])
            for q, t, y, sig in obs
        ]
    )


def events(data, p, e, h):
    t, y, s, q = data
    n = np.rint((t - e) / p).astype(int)
    x = (t - e - p * n) * 24
    keep = (abs(x) < min(11.9 * p, max(2.6, 1.85 * h))) & (abs(y) < 6 * s)
    n, x, y, s, q = [v[keep] for v in [n, x, y, s, q]]
    if len(n) < 4:
        return np.empty((4, 0))
    first = n.min()
    n = n - first
    m = kernel(x, h)
    u = 1 / s**2

    def b(v):
        return np.bincount(n, weights=v)

    # Project out an intercept and a slope separately within each event.
    sw = b(u)
    mid = b(u * x) / np.maximum(sw, 1e-20)
    z = x - mid[n]
    temp = (
        m
        - (b(u * m) / np.maximum(sw, 1e-20))[n]
        - z * (b(u * z * m) / np.maximum(b(u * z * z), 1e-20))[n]
    )
    wt = b(u * temp * temp)
    score = -b(u * temp * y)
    g = (
        (wt > 0)
        & (b(m) > 0.43 * max(1, h / 0.4904))
        & (b(x < -0.65 * h) >= 2)
        & (b(x > 0.65 * h) >= 2)
    )
    return np.array(
        [
            np.arange(len(g))[g] + first,
            score[g] / wt[g],
            wt[g],
            (b(q * u)[g] / sw[g]).round(),
        ]
    )


def stats(a):
    n, d, w, q = a
    if len(n) < 2:
        return (np.nan,) * 3
    depth = np.average(d, weights=w)
    noise = max(1, np.sqrt(np.sum((d - depth) ** 2 * w) / (len(n) - 1)))
    return depth, noise / np.sqrt(w.sum()), depth * np.sqrt(w.sum()) / noise


def details(a):
    n, d, w, q = a
    dep, err, snr = stats(a)
    result = dict(ne=len(d), dep=dep, err=err, snr=snr)
    if len(d) < 4:
        return result
    even, odd = [stats(a[:, n % 2 == i]) for i in (0, 1)]
    result.update(
        oe=(even[0] - odd[0]) / np.hypot(even[1], odd[1]),
        first=stats(a[:, n <= np.median(n)])[2],
        last=stats(a[:, n > np.median(n)])[2],
        loo=stats(np.delete(a, (w * d).argmax(), axis=1))[2],
        nqpos=sum(np.sum(w[q == i] * d[q == i]) > 0 for i in np.unique(q)),
    )
    return result


def refine(data, p, e, h, dep):
    t, y, s, q = data
    n = np.rint((t - e) / p)
    x = (t - e - p * n) * 24
    cut = (abs(x) < min(11.95 * p, 1.6 * h + 0.5)) & (abs(y) < 6 * s)
    x, n, y, s = [v[cut] for v in [x, n, y, s]]
    f = n.min()
    span = max(1, np.ptp(n))
    u = (n - f) / span

    def cost(v):
        a, b, width, d = v
        return (y + d * kernel(x - h * (a + (b - a) * u), width * h)) / s

    fit = least_squares(
        cost,
        [0, 0, 1, dep],
        bounds=([-0.5, -0.5, 0.55, 0], [0.5, 0.5, 1.5, 4 * dep + 80]),
        loss="soft_l1",
        x_scale="jac",
        f_scale=2,
        max_nfev=25,
    )
    a, b, width, d = fit.x
    return (
        p + (b - a) * h / (24 * span),
        e + (a - f * (b - a) / span) * h / 24,
        h * width,
    )


def prior(k, p):
    found = set()
    for name, per, ep, dur in refs()[k]:
        if not per > 0:
            continue
        ratio = max(per / p, p / per)
        if ratio < 1.001:
            found.add(name)
        elif ratio < 16.01 and abs(ratio / round(ratio) - 1) < 0.0006:
            found.add("alias_" + name)
    return ",".join(sorted(found)) or "-"


def vet(k):
    dest = R / f"vet/{k}.csv"
    f = pd.read_csv(R / f"peaks/{k}.csv")
    if f.empty:
        dest.write_text("kic\n")
        return
    z = stack(curves(k))
    rows = []
    for row in f.itertuples():
        p, e, h = row.p, row.e, row.h
        a = events(z, p, e, h)
        dep, err, snr = stats(a)
        if snr > 4.6:
            p, e, h = refine(z, p, e, h, dep)
            a = events(z, p, e, h)
        rows.append(
            dict(
                kic=k,
                p=p,
                e=e,
                h=h,
                prior=prior(k, p),
                box=row.box,
                inv=row.maxbright,
                raw=snr,
                **details(a),
            )
        )
    pd.DataFrame(rows).to_csv(dest, index=False)


def table():
    f = pd.concat(
        [df for path in (R / "vet").glob("*.csv") if len(df := pd.read_csv(path))],
        ignore_index=True,
    )
    f = f.merge(targets(), left_on="kic", right_on="kepid")
    f["ratio"] = f.h / (1.815 * f.p ** (1 / 3) * f.rad / f.mass ** (1 / 3))
    return f.sort_values("snr", ascending=False)


if __name__ == "__main__":
    (R / "vet").mkdir(exist_ok=True)
    ids = [
        int(x.stem)
        for x in (R / "peaks").glob("*.csv")
        if not (R / "vet" / x.name).exists()
    ]
    print(len(ids), flush=True)
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(vet, ids))
    f = table()
    print(f.drop_duplicates("kic").iloc[:15, :16].round(3).to_string(index=False))
