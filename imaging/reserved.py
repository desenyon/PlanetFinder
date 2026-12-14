"""Reserved-quarter Kepler check with a Matern 3/2 model of stellar variability."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize

root = Path(__file__).resolve().parents[1]
src = root / "data/k4/lc"
clocks = pd.read_csv(root / "results/k5/frozen/single4.csv").query("kic==9412623")


def clock(p):
    r = clocks.loc[(clocks.p - p).abs().idxmin()]
    return r.p, r.e, r.h


keys = {
    "inner": clock(11.159),
    "outer": clock(18.617),
    "known": (6.1082945, 131.8756, 3.493),
}


def delta(t, p, e):
    return (t - e + 0.5 * p) % p - 0.5 * p


def corr(dx, amp, tau, white):
    r = np.sqrt(3) * abs(dx) / tau
    return amp**2 * (1 + r) * np.exp(-r) + np.eye(len(r)) * white**2


def load(q):
    a = fits.getdata(src / f"9412623-{q}.fits")
    t = a["TIME"].astype(float)
    y = a["PDCSAP_FLUX"].astype(float)
    good = (a["SAP_QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
    t, y = t[good], y[good]
    y = 1e6 * (y / np.median(y) - 1)
    noise = np.median(a["PDCSAP_FLUX_ERR"][good] / a["PDCSAP_FLUX"][good]) * 1e6
    out = np.ones(len(t), bool)
    for p, e, h in keys.values():
        out &= abs(delta(t, p, e)) * 24 > h * 0.8 + 1
    # Fit a stationary correlated noise model in short disjoint blocks off transit.
    blocks = []
    for start in np.arange(t.min(), t.max(), 2):
        m = out & (t >= start) & (t < start + 2)
        if m.sum() < 40:
            continue
        z = y[m]
        if np.ptp(z) > 4000:
            continue
        x = t[m]
        blocks.append((24 * (x[:, None] - x), np.column_stack([z, np.ones(len(z))])))

    def loss(v):
        result = 0.0
        for dx, vals in blocks:
            L = cholesky(corr(dx, *np.exp(v)), lower=True, check_finite=False)
            z, w = solve_triangular(L, vals, lower=True, check_finite=False).T
            res = z - (w @ z) / (w @ w) * w
            result += res @ res + 2 * np.log(np.diag(L)).sum() + np.log(w @ w)
        return result

    ans = minimize(
        loss,
        np.log([200, 10, noise]),
        bounds=np.log([[1, 5000], [1, 240], [0.7 * noise, 2 * noise]]),
    )
    if not ans.success:
        raise RuntimeError(ans.message)
    print("quarter", q, "cadence pipeline", noise, "fit", np.exp(ans.x), flush=True)
    return t, y, np.exp(ans.x)


def measure(obs, key, shift=0):
    p, e, h = keys[key]
    vals = []
    for t, y, par in obs:
        ok = np.ones(len(t), bool)
        for b, (p0, e0, h0) in keys.items():
            if b != key or shift:
                ok &= abs(delta(t, p0, e0)) * 24 > 0.7 * h0 + 0.6
        epoch = e + shift / 24
        for n in range(
            int(np.ceil((t[0] - epoch) / p)), 1 + int(np.floor((t[-1] - epoch) / p))
        ):
            mid = n * p + epoch
            i, j = np.searchsorted(t, [mid - 1.25, mid + 1.25])
            m = ok[i:j]
            x = (t[i:j][m] - mid) * 24
            if (
                min(sum(x < -0.7 * h), sum(x > 0.7 * h)) < 5
                or sum(abs(x) < 0.5 * h) < 0.45 * h / 0.49
            ):
                continue
            z = y[i:j][m]
            shape = np.clip(0.5 + (0.5 * h - abs(x)) / np.hypot(0.17 * h, 0.4904), 0, 1)
            L = cholesky(corr(x[:, None] - x, *par), lower=True, check_finite=False)
            tmp, f, c, l = solve_triangular(
                L,
                np.stack([shape, z, np.ones_like(x), x], axis=1),
                lower=True,
                check_finite=False,
            ).T
            a = np.stack([c, l], axis=1)
            tmp -= a @ np.linalg.lstsq(a, tmp, rcond=None)[0]
            vals.append((-tmp @ f, tmp @ tmp))
    if len(vals) < 4:
        return [len(vals)] + [np.nan] * 3
    s, w = np.array(vals).T
    dep = s.sum() / w.sum()
    scale = np.linalg.norm(s - dep * w) / w.sum() * np.sqrt(len(w) / (len(w) - 1))
    return [len(vals), dep, w.sum() ** -0.5, scale]


if __name__ == "__main__":
    obs = [load(q) for q in range(14, 18)]
    rows = []
    for name, (p, e, h) in keys.items():
        center = measure(obs, name)
        ctrl = np.array(
            [
                measure(obs, name, offset)
                for offset in np.linspace(2 * h, 24 * p - 2 * h, 401)
            ]
        )
        z = ctrl[:, 1] / ctrl[:, 2]
        err = max(center[2], center[3], np.nanstd(z, ddof=1) * center[2])
        print(
            name,
            center,
            "controls",
            np.nanstd(z, ddof=1),
            "adopted",
            err,
            "S/N",
            center[1] / err,
            flush=True,
        )
        rows.append((name, *center, np.nanstd(z, ddof=1), err))
    pd.DataFrame(
        rows,
        columns=[
            "key",
            "n",
            "depth",
            "gp_error",
            "cluster_error",
            "control_scale",
            "error",
        ],
    ).to_csv("kepler_check.csv", index=False)
