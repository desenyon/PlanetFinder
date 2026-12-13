"""Freeze training ephemerides before fetching any reserved data."""

import hashlib
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from assess3 import compare_lists, match, measure, metrics, stat
from gather3 import R, fetch
from hunt3 import observations, plan
from vet import model


def trainfit(obs, p, e, h):
    chunks = []
    for s, t, y, sig in obs:
        cycle = np.rint((t - e) / p)
        x = (t - e - p * cycle) * 24
        k = (abs(x) < min(2 * h, 11.95 * p)) & (abs(y) < 6 * sig)
        chunks.append(np.array([cycle[k], x[k], y[k], np.full(k.sum(), sig)]))
    n, x, y, sig = np.hstack(chunks)
    n0 = n.min()
    span = max(np.ptp(n), 1)
    u = (n - n0) / span

    # Anchor the first and last predicted times. All parameters use only training sectors.
    def err(v):
        a, b, width, d = v
        return (y + d * model(x - h * ((1 - u) * a + u * b), h * width)) / sig

    d = max(1.0, stat(measure(obs, p, e, h))[0])
    fit = least_squares(
        err,
        [0, 0, 1, d],
        bounds=([-0.45, -0.45, 0.55, 0], [0.45, 0.45, 1.55, d * 3 + 50]),
        loss="soft_l1",
        f_scale=2,
        x_scale="jac",
        max_nfev=35,
    )
    a, b, width, dep = fit.x
    return (
        p + h * (b - a) / (24 * span),
        e + (a - n0 * (b - a) / span) * h / 24,
        h * width,
        dep,
    )


def alias(tic, p):
    for source, per in compare_lists().get(tic, []):
        if source not in ("known", "list", "raven"):
            continue
        ratio = max(p / per, per / p)
        if abs(ratio - round(ratio)) < 0.003 * ratio and ratio < 15:
            return True
    return False


def freeze(lo, hi):
    a = pd.read_csv(R / "ranked.csv")
    pl = plan()
    sub = pl[(pl["rank"] >= lo) & (pl["rank"] < hi) & pl.reserve]
    assert all((R / f"assess/{i}.csv").exists() for i in sub.tic)
    a = a[a.tic.isin(sub.tic)].query(
        "score>=4.3 and n>=4 and single<.75*snr and maxbright<14"
    )
    arr = []
    for tic, g in a.groupby("tic"):
        obs = observations(tic)
        saved = []
        for row in g.itertuples():
            if alias(tic, row.p) or any(abs(row.p / q - 1) < 0.004 for q in saved):
                continue
            p, e, h, dep = trainfit(obs, row.p, row.e, row.h)
            events = measure(obs, p, e, h)
            if len(events) < 4:
                continue
            n, k, d, sd, snr, chi, odd, single, pos, peak = metrics(events)
            half, he = stat(measure(obs, p, e + p / 2, h))
            if not (
                snr > 5.6
                and chi < 3.2
                and k >= 2
                and single < 0.78 * snr
                and pos >= 0.6 * k
            ):
                continue
            s = sub[sub.tic == tic].s.iloc[0]
            arr.append(
                [
                    tic,
                    s,
                    p,
                    e,
                    h,
                    match(tic, p),
                    d,
                    sd,
                    snr,
                    chi,
                    n,
                    odd,
                    half / he,
                    single,
                    peak,
                    row.score,
                ]
            )
            saved.append(p)
            if len(saved) >= 3:
                break
    return pd.DataFrame(
        arr,
        columns="tic reserve p epoch h prior d err snr chi n odd half single peak score".split(),
    )


def test(batch):
    file = R / f"frozen_{batch}.csv"
    info = R / f"frozen_{batch}.sha256"
    if not file.exists():
        lo, hi = map(int, batch.split("_"))
        df = freeze(lo, hi)
        df.to_csv(file, index=False)
        info.write_text(hashlib.sha256(file.read_bytes()).hexdigest())
    assert info.read_text() == hashlib.sha256(file.read_bytes()).hexdigest()
    df = pd.read_csv(file)
    pl = plan()
    jobs = pl[pl.reserve & pl.tic.isin(df.tic)]
    print("Predictions and targets", len(df), len(jobs), flush=True)
    with ThreadPoolExecutor(6) as pool:
        assert all(pool.map(fetch, jobs.itertuples()))
    results = []
    for r in df.itertuples():
        obs = observations(r.tic, reserve=True)
        a = measure(obs, r.p, r.epoch, r.h)
        d, u = stat(a)
        delta = (d - r.d) / np.hypot(u, r.err)
        results.append([len(a), d, u, d / u, delta])
    out = df.join(
        pd.DataFrame(
            results, columns="Ntest test_depth test_err test_snr difference".split()
        )
    ).sort_values("test_snr", ascending=False)
    out.to_csv(R / f"held_{batch}.csv", index=False)
    print(
        out[
            [
                "tic",
                "p",
                "prior",
                "snr",
                "chi",
                "d",
                "Ntest",
                "test_depth",
                "test_snr",
                "difference",
            ]
        ]
        .head(10)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    test(sys.argv[1])
