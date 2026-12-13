"""Blind local search after removing listed ephemerides, followed by a cross-sector check."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from expand import R
from inspect_lc import phase
from survey import catalog
from validation import obs_for


def init():
    global cats
    cats = catalog()
    df = pd.read_csv("results/events.csv")
    wanted = set(int(f.name.split("-")[0]) for f in Path("data/lc").glob("*.fits"))
    df = df[df.ticid.isin(wanted)].sort_values("model_snr", ascending=False)
    for tic, sub in df.groupby("ticid"):
        extra = []
        for r in sub.itertuples():
            if not r.period > 0 or any(
                abs(p / r.period - 1) < 0.002 for p, _, _ in extra
            ):
                continue
            extra.append((r.period, r.time0bt + 2457000, min(6.0, r.duration)))
            if len(extra) == 4:
                break
        cats[tic] = list(cats.get(tic, [])) + extra


def trial(tic):
    data = []
    for s, t, y, sig in obs_for(tic, cats):
        k = abs(y) < 5 * sig
        b = pd.DataFrame(dict(t=t[k], y=y[k])).groupby(np.floor(t[k] * 96))
        if len(b) < 400:
            continue
        data.append((s, np.array([b.t.mean(), b.y.mean(), sig / np.sqrt(b.y.count())])))
    if len(data) < 2:
        return []
    # Discover in a group of neighboring sectors, keeping other sectors separate.
    options = [[(i, a) for i, a in data if s <= i < s + 4] for s, _ in data]
    train = max(
        (g for g in options if len(g) < len(data)),
        key=lambda g: sum(len(a[0]) for i, a in g),
    )
    test = [a for i, a in data if i not in [s for s, _ in train]]
    t, y, err = np.hstack([a for i, a in train])
    u, v, w = np.hstack(test)
    bls = BoxLeastSquares(t, y, err)
    out = []
    grid = np.exp(np.arange(np.log(0.65), np.log(8), 0.02 / np.ptp(t)))
    res = bls.power(grid, [0.045, 0.075, 0.11, 0.15], objective="snr", oversample=5)
    power = res.power.copy()
    for _ in range(6):
        i = np.argmax(power)
        if power[i] < 5.75:
            break
        p = grid[i]
        d = res.duration[i]
        e = res.transit_time[i]
        power[abs(grid / p - 1) < 2 * d / np.ptp(t)] = -np.inf
        # Allow for cycle count uncertainty on a multi-year baseline.
        dp = d * p / np.ptp(t)
        trial_grid = np.arange(p - dp, p + dp, d * p / (5 * np.ptp(np.r_[t, u])))
        # Fast binned fold at a fixed seed epoch using C-level histogram intervals.
        scores = []
        for q in trial_grid:
            dt = np.abs(phase(u, q, e))
            k = dt < d / 2
            base = (dt > d) & (dt < min(0.5 * q, 2 * d))
            if k.sum() < 8 or base.sum() < 10:
                scores.append(-np.inf)
                continue
            wi = 1 / w[k] ** 2
            wb = 1 / w[base] ** 2
            scores.append(
                ((wb @ v[base]) / wb.sum() - (wi @ v[k]) / wi.sum())
                / np.sqrt(1 / wi.sum() + 1 / wb.sum())
            )
        j = np.argmax(scores)
        out.append(
            [
                tic,
                ",".join(str(s) for s, a in train),
                p,
                e,
                d * 24,
                res.depth[i],
                res.power[i],
                trial_grid[j],
                scores[j],
                len(scores),
            ]
        )
    return out


if __name__ == "__main__":
    ids = sorted(set(int(f.name.split("-")[0]) for f in Path("data/lc").glob("*.fits")))
    with ProcessPoolExecutor(5, initializer=init) as pool:
        results = []
        for i, arr in enumerate(pool.map(trial, ids)):
            results.extend(arr)
            if i % 20 == 0:
                print(i, len(results), flush=True)
    df = pd.DataFrame(
        results,
        columns="tic discovery_sectors initial_period epoch hours depth initial_snr period test_snr trials".split(),
    )
    df["weaker"] = df[["initial_snr", "test_snr"]].min(axis=1)
    df.sort_values("weaker", ascending=False).to_csv(R / "residual.csv", index=False)
