"""Fit the known Kepler-65 RV companion and test a 106-day term at frozen transit phase."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from kcatalog import D

R = Path("results/k6")


def fit():
    row = (
        pd.read_csv(R / "frozen/extended1.csv")
        .query("kic==5866724 and 106<p<107")
        .iloc[0]
    )
    a = np.array(
        [
            line.split()[2:6]
            for line in open(D / "rv.tsv")
            if line.startswith("K00085\tk00085")
        ],
        float,
    )
    t, y, s, activity = a.T
    t -= 4833
    t0 = np.mean(t)
    columns = [np.ones(len(t))]
    for r in pd.read_csv(D / "koi.csv").query("kepid==5866724").itertuples():
        columns.append(-np.sin(2 * np.pi * (t - r.koi_time0bk) / r.koi_period))
    trial = -np.sin(2 * np.pi * (t - row.e) / row.p)
    out = []
    for eccentric in [False, True]:
        for trend in [False, True]:
            for active in [False, True]:
                X = np.array(
                    columns
                    + ([(t - t0) / 1000] if trend else [])
                    + ([trial] if active else [])
                ).T

                def residual(v):
                    if eccentric:
                        per, amp, angle, e, w = v[:5]
                        lin = v[5:]
                    else:
                        per, amp, angle = v[:3]
                        e = w = 0.0
                        lin = v[3:]
                    M = 2 * np.pi * (t - t0) / per + angle - w
                    E = M
                    for _ in range(8):
                        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
                    theta = 2 * np.arctan2(
                        np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)
                    )
                    rv = amp * (np.cos(theta + w) + e * np.cos(w))
                    return (y - rv - X @ lin) / np.hypot(s, 5.0082)

                phi = 2 * np.pi * (t - t0) / 257.895
                m = np.linalg.lstsq(
                    np.column_stack([np.cos(phi), np.sin(phi)]), y, rcond=None
                )[0]
                ang = np.arctan2(-m[1], m[0])
                fits = []
                for w in [-2, 0, 2] if eccentric else [0]:
                    init = [257.895, 20, ang, 0.1 if eccentric else 0, w] + [
                        0
                    ] * X.shape[1]
                    lo = [249, 0, -12, 0, -10] + [-200] * X.shape[1]
                    hi = [
                        267,
                        60,
                        12,
                        0.65 if eccentric else 1.0e-10,
                        10 if eccentric else 1.0e-10,
                    ] + [200] * X.shape[1]
                    if not eccentric:
                        for vals in (init, lo, hi):
                            del vals[3:5]
                    fits.append(
                        least_squares(residual, init, bounds=(lo, hi), x_scale="jac")
                    )
                g = min(fits, key=lambda x: x.cost)
                cols = list(range(len(g.x)))
                J = g.jac[:, cols]
                cov = np.linalg.pinv(J.T @ J) * max(
                    1, 2 * g.cost / (len(t) - len(cols))
                )
                out.append(
                    [
                        len(t),
                        eccentric,
                        trend,
                        active,
                        g.x[0],
                        g.x[1],
                        g.x[3] if eccentric else 0,
                        g.x[-1] if active else np.nan,
                        np.sqrt(cov[-1, -1]) if active else np.nan,
                        2 * g.cost,
                        2 * g.cost + np.log(len(t)) * len(cols),
                    ]
                )
    f = pd.DataFrame(
        out,
        columns="n free_e trend trial outer_period outer_K outer_e trial_K err chi2 bic".split(),
    )
    print(f.round(3).to_string(index=False))
    f.to_csv(R / "rv65.csv", index=False)


if __name__ == "__main__":
    fit()
