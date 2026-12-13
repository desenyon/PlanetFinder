"""Fit a finite-exposure transit. Q12 onward one-minute data replace, rather than duplicate, long cadences."""

import batman
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares

from khunt import D, R, curves, phase
from kpixel import K, signals

P, E, H = signals()["test"]
C = 225
M = 1.0123
RS = 1.0


def lc():
    rows = []
    for q, t, y, s in curves(K, col="SAP_FLUX") + curves(K, True, col="SAP_FLUX"):
        n = np.rint((t - E) / P).astype(int)
        x = phase(t, P, E) * 24
        ix = np.flatnonzero((abs(x) < 3) & (abs(y) < 5 * s))
        for i in np.split(ix, np.flatnonzero(np.diff(n[ix])) + 1):
            a, b = x[i], y[i]
            good = abs(a) > 0.95
            if (a < -0.95).sum() < 2 or (a > 0.95).sum() < 2:
                continue
            z = b - np.polyval(np.polyfit(a[good], b[good], 1), a)
            rows.extend(zip(t[i], a, z, np.full(len(i), q), np.full(len(i), s), n[i]))
    return pd.DataFrame(rows, columns="t x y q sig n".split())


def data():
    a = lc()
    a["width"] = 0.49043
    b = pd.read_csv(R / "short.csv")
    b["width"] = 0.01635
    mix = pd.concat([a[a.q < 12], b], ignore_index=True)
    return {"long": a, "short": b, "mix": mix, "early": a[a.q < 12]}


grid = np.linspace(-3.0, 3.0, 3601)


def shape(v, rs=RS):
    delta, dr, k, b = v
    p = P + dr / 24 / 225
    z = batman.TransitParams()
    z.t0 = 0.0
    z.per = p
    z.rp = k
    z.a = 4.2083 * M ** (1 / 3) * p ** (2 / 3) / rs
    z.inc = np.degrees(np.arccos(b / z.a))
    z.ecc = 0.0
    z.w = 90.0
    z.u = [0.3931, 0.2679]
    z.limb_dark = "quadratic"
    flux = batman.TransitModel(z, grid / 24).light_curve(z)
    t14 = (
        24
        * p
        / np.pi
        * np.arcsin(np.sqrt(max(0, (1 + k) ** 2 - b * b) / (z.a**2 - b * b)))
    )
    return 1e6 * (1 - flux), t14


def profile(v, x, n, w, rs=RS):
    y, h = shape(v, rs)
    u = x - v[0] - (n - C) * v[1] / 225
    a = cumulative_trapezoid(y, grid, initial=0.0)
    return (np.interp(u + w * 0.5, grid, a) - np.interp(u - w * 0.5, grid, a)) / w


def fit(a, rs=RS):
    a = a[abs(a.x) < 1.45]
    x, n, y, s, w = a[["x", "n", "y", "sig", "width"]].to_numpy().T

    def cost(v):
        return (y + profile(v, x, n, w, rs)) / s

    fit = least_squares(
        cost,
        [0, 0, 0.012, 0.984],
        bounds=([-0.4, -0.4, 0.002, 0.7], [0.4, 0.4, 0.06, 1.01]),
        x_scale="jac",
        diff_step=0.000001,
        ftol=1e-11,
    )
    v = fit.x
    cov = np.linalg.pinv(fit.jac.T @ fit.jac) * np.mean(fit.fun**2)
    err = np.sqrt(np.diag(cov))
    p = P + v[1] / 24 / 225
    epoch = E + C * P + v[0] / 24
    y0, dur = shape(v, rs)
    dchi = (y / s) @ (y / s) - 2 * fit.cost
    return dict(
        p=p,
        dp=err[1] / 24 / 225,
        bkjd=epoch,
        dt=err[0] / 24,
        k=v[2],
        dk=err[2],
        b=v[3],
        db=err[3],
        t14=dur,
        depth=y0.max(),
        dchi=dchi,
        rp=rs * 109.076 * v[2],
        delta=v[0],
        dr=v[1],
    )


def rv(p, e):
    m = np.array(
        [
            line.split()[2:5]
            for line in open(D / "rv.tsv")
            if line.startswith("K01909\tk01909")
        ],
        float,
    )
    t, y, s = m.T
    rows = []
    for model in ("one", "multi"):
        terms = [np.ones(len(t)), -np.sin(2 * np.pi * (t - 4833 - e) / p)]
        if model == "multi":
            terms.extend(
                -np.sin(2 * np.pi * (t - 4833 - ep) / per)
                for key, (per, ep, _) in signals().items()
                if key != "test"
            )
        a = np.array(terms).T
        fit = np.linalg.lstsq(a, y, rcond=None)[0]
        err = np.sqrt(
            np.diag(np.linalg.inv(a.T @ a))
            * ((a @ fit - y) ** 2).sum()
            / (len(y) - len(terms))
        )
        rows.append(dict(model=model, n=len(y), K=fit[1], error=err[1]))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ds = data()
    a = pd.DataFrame(
        [dict(sample=k, **fit(v)) for k, v in ds.items()]
        + [dict(sample="larger", **fit(ds["mix"], 1.068))]
    )
    print(a.to_string(index=False))
    a.to_csv(R / "models.csv", index=False)
    f = a.query('sample=="mix"').iloc[0]
    v = rv(f.p, f.bkjd)
    v.to_csv(R / "velocity.csv", index=False)
    print(v)
