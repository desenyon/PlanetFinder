"""Test for edges at the predicted ingress and egress, relative to shifted controls."""

import numpy as np
import pandas as pd

from khunt import R, curves, phase
from kvets import stack


def profile(z, p, e, h):
    t, y, s, q = z
    x = phase(t, p, e) * 24 / h
    n = np.rint((t - e) / p).astype(int)
    use = (abs(x) < 1.6) & (abs(y) < 5 * s)
    x, n, y, s = [v[use] for v in [x, n, y, s]]
    if not n.size:
        return np.nan, np.nan
    n -= n.min()

    def regress(intransit, outside):
        def sums(a):
            return np.bincount(n, weights=a)

        w = (intransit | outside) / s**2
        total = np.maximum(sums(w), 1e-15)
        u = x - (sums(w * x) / total)[n]
        m = intransit.astype(float)
        k = (
            m
            - (sums(w * m) / total)[n]
            - u * (sums(w * u * m) / np.maximum(sums(w * u * u), 1e-15))[n]
        )
        a = sums(k * y * w)
        b = sums(k * k * w)
        ok = (
            (sums(intransit) > 0)
            & (sums(outside & (x < 0)) > 0)
            & (sums(outside & (x > 0)) > 0)
            & (b > 1e-18)
        )
        if ok.sum() < 2:
            return np.nan
        return -a[ok].sum() / b[ok].sum()

    deep = regress(abs(x) < 0.46, (abs(x) > 0.65) & (abs(x) < 1.6))
    edge = regress((abs(x) > 0.25) & (abs(x) < 0.48), (abs(x) > 0.52) & (abs(x) < 0.75))
    return deep, edge


def run(k, p, e, h):
    z = stack(curves(k, col="SAP_FLUX") + curves(k, True, col="SAP_FLUX"))
    rows = []
    for shift in np.linspace(0, 1, 361)[:-1]:
        if shift != 0 and min(shift, 1 - shift) * 24 * p < 2 * h:
            continue
        rows.append([shift, *profile(z, p, e + shift * p, h)])
    a = pd.DataFrame(rows, columns=["shift", "core", "edge"])
    a.to_csv(R / f"edges_{k}_{p:.4f}.csv", index=False)
    print(
        k,
        p,
        a.iloc[0, 1:].round(2).to_list(),
        a.iloc[1:, 1:].std().round(2).to_list(),
        (a.iloc[0, 1:] / a.iloc[1:, 1:].std()).round(2).to_list(),
    )
    t, y, s, q = z
    x = phase(t, p, e) * 24 / h
    w = (abs(y) < 5 * s) / s**2
    bins = np.arange(-2.05, 2.051, 0.1)

    def summ(a):
        return np.histogram(x, bins=bins, weights=a)[0]

    f = pd.DataFrame(
        dict(
            phase=bins[:-1] + 0.05, ppm=summ(y * w) / summ(w), err=1 / np.sqrt(summ(w))
        )
    )
    f.to_csv(R / f"profile_{k}_{p:.4f}.csv", index=False)
    print(np.round(f.ppm.values).astype(int))


if __name__ == "__main__":
    a = pd.concat([pd.read_csv(p) for p in (R / "frozen").glob("*.csv")])
    for k, p in [(5866724, 106.40339), (5289854, 4.11762), (8242434, 40.74424)]:
        for r in a[(a.kic == k) & (abs(a.p - p) < 0.0001)].itertuples():
            run(k, r.p, r.e, r.h)
