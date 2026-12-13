"""Measure residual peaks on untrimmed data with local baselines and check for aliases."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import residual
from expand import R
from validation import depths, obs_for, quick, summary


def check(item):
    tic, df = item
    masked = residual.cats
    obs = obs_for(tic, masked)
    extra = [o for o in quick(tic, masked) if o[0] not in {s for s, *_ in obs}]
    out = []
    for r in df.itertuples():
        p, e, h = r.period, r.epoch, r.hours
        ratio = np.array([a[0] for a in masked[tic]]) / p
        alias = any(
            np.any(np.abs(ratio - i / j) < 0.005 * (i / j))
            for i in range(1, 7)
            for j in range(1, 5)
        )
        a = depths(obs, p, e, h)
        if len(a) < 3:
            continue
        d, err = summary(a)
        odd, oe = summary(a[a[:, 1] % 2 == 1])
        even, ee = summary(a[a[:, 1] % 2 == 0])
        half, he = summary(depths(obs, p, e, h, p / 2))
        chi = np.sum(((a[:, -2] - d) / a[:, -1]) ** 2) / (len(a) - 1)
        part = np.isin(a[:, 0], list(map(int, str(r.discovery_sectors).split(","))))
        x, xe = summary(a[part])
        y, ye = summary(a[~part])
        add = depths(extra, p, e, h)
        z, ze = summary(add)
        out.append(
            [
                tic,
                p,
                e,
                h,
                alias,
                len(a),
                d,
                d / err,
                chi,
                (odd - even) / np.hypot(oe, ee),
                half / he,
                x / xe,
                y / ye,
                len(add),
                z,
                ze,
            ]
        )
    return out


if __name__ == "__main__":
    data = pd.read_csv(R / "residual.csv")
    subset = data.query("weaker>5.5 and depth<5000")
    with ProcessPoolExecutor(4, initializer=residual.init) as ex:
        a = [r for rows in ex.map(check, subset.groupby("tic")) for r in rows]
    df = pd.DataFrame(
        a,
        columns="tic p epoch hours alias windows depth snr chi odd_even half train test n_extra extra err".split(),
    ).sort_values("snr", ascending=False)
    df.to_csv(R / "retest.csv", index=False)
    print(
        df.query(
            "not alias and snr>6 and train>3 and test>3 and abs(half)<4 and chi<4 and abs(odd_even)<4"
        )
        .drop_duplicates("tic")
        .head(12)
        .round(3)
        .to_string(index=False)
    )
