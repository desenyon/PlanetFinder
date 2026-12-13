"""Full-cadence event, parity, sector and literature checks on the training sample."""

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from expand import periods
from hunt3 import R, observations
from vet import model


@lru_cache
def compare_lists():
    sources = {}
    for tic, ps in periods().items():
        sources[tic] = [("known", p) for p in ps]

    def add(path, kind, tc="tic", per="period"):
        a = pd.read_csv(path, usecols=[tc, per]).dropna()
        for tic, p in a[[tc, per]].itertuples(index=False):
            if p > 0:
                sources.setdefault(int(tic), []).append((kind, p))

    add("results/events.csv", "TCE", "ticid")
    for f in Path("data").glob("raven-*.csv"):
        add(f, "raven", "ticid", "bls_per")
    for f in Path("data/alternate").glob("all_signals_*gz"):
        add(f, "search")
    add("data/alternate/candidates_allsky.csv", "list", "TIC", "P_d")
    add("data/alternate/ephemerides.csv", "list", "TIC", "period_d")
    return sources


def match(tic, p):
    return (
        ",".join(
            sorted(
                {k for k, v in compare_lists().get(tic, []) if abs(v / p - 1) < 0.002}
            )
        )
        or "-"
    )


def measure(obs, p, e, h):
    data = []
    pad = min(max(h * 1.8, 2.4), p * 11.9, 8.0)
    if pad < 0.75 * h:
        return np.empty((0, 4))
    for s, t, y, sig in obs:
        n = np.rint((t - e) / p).astype(int)
        x = (t - e - p * n) * 24
        keep = abs(x) < pad
        if not keep.any():
            continue
        n, x, y = n[keep], x[keep], y[keep]
        off = n.min()
        n = n - off

        def sumby(v):
            return np.bincount(n, v)

        m = -model(x, h)
        nn = np.bincount(n)
        good = (
            (sumby(-m) > h * 11)
            & (sumby((x < -0.5 * h) * 1.0) > 7)
            & (sumby((x > 0.5 * h) * 1.0) > 7)
        )
        if not good.any():
            continue
        a, b, c, d, z = (
            nn[good],
            sumby(x)[good],
            sumby(x * x)[good],
            sumby(m)[good],
            sumby(x * m)[good],
        )
        v = (c * d - b * z) / (a * c - b * b)
        w = (a * z - b * d) / (a * c - b * b)
        power = sumby(m * m)[good] - v * d - w * z
        depth = (
            sumby(m * y)[good] - v * sumby(y)[good] - w * sumby(x * y)[good]
        ) / power
        data.append(
            np.column_stack(
                [
                    np.full_like(depth, s),
                    off + np.where(good)[0],
                    depth,
                    sig / np.sqrt(power),
                ]
            )
        )
    return np.vstack(data) if data else np.empty((0, 4))


def stat(a):
    if not len(a):
        return np.nan, np.inf
    w = a[:, 3] ** -2
    return (w @ a[:, 2]) / w.sum(), 1 / np.sqrt(w.sum())


def metrics(a):
    d, u = stat(a)
    sub = np.unique(a[:, 0])
    z = [stat(a[a[:, 0] == s]) for s in sub]
    par = [stat(a[a[:, 1] % 2 == i]) for i in [0, 1]]
    odd = (par[0][0] - par[1][0]) / np.hypot(par[0][1], par[1][1])
    chi = np.mean(((a[:, 2] - d) / a[:, 3]) ** 2)
    single = np.max(a[:, 2] / a[:, 3])
    return [
        len(a),
        len(sub),
        d,
        u,
        d / u,
        chi,
        odd,
        single,
        sum(d0 > 0 for d0, u0 in z),
        max(d0 / u0 for d0, u0 in z),
    ]


def assess(tic):
    obs = observations(tic)
    peaks = pd.read_csv(R / f"fastpeaks/{tic}.csv")
    rows = []
    for r in peaks.query("box>6.25").itertuples():
        h = r.h * 1.15
        a = measure(obs, r.p, r.epoch, h)
        if len(a) < 3:
            continue
        details = metrics(a)
        half, he = stat(measure(obs, r.p, r.epoch + r.p / 2, h))
        rows.append(
            [
                tic,
                r.p,
                r.epoch,
                h,
                r.box,
                r.maxbright,
                match(tic, r.p),
                *details,
                half / he,
            ]
        )
    out = pd.DataFrame(
        rows,
        columns="tic p e h box maxbright prior n sectors depth err snr chi odd single pos strongest half".split(),
    )
    out.to_csv(R / f"assess/{tic}.csv", index=False)


def refresh():
    (R / "assess").mkdir(exist_ok=True)
    for path in sorted((R / "fastpeaks").glob("*.csv")):
        if not (R / "assess" / path.name).exists():
            assess(int(path.stem))
    df = pd.concat(
        [
            pd.read_csv(f)
            for f in (R / "assess").glob("*.csv")
            if f.stat().st_size > 115
        ],
        ignore_index=True,
    )
    df.to_csv(R / "measured.csv", index=False)
    a = df.query(
        "sectors>=2 and snr>5.6 and chi<3 and abs(odd)<3.5 and abs(half)<4 and pos>=sectors*.6 and single<.8*snr"
    ).copy()
    a["score"] = a.snr / np.sqrt(np.maximum(a.chi, 1)) - 0.35 * (a.maxbright - 6).clip(
        lower=0
    )
    a = a.sort_values("score", ascending=False)
    a.to_csv(R / "ranked.csv", index=False)
    print("Total peaks measured", len(df), "selected", len(a), a.tic.nunique())
    print(a.drop_duplicates("tic").head(18).round(4).to_string(index=False))


if __name__ == "__main__":
    refresh()
