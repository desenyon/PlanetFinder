"""Post hoc checks of the line-curvature period in both photometry and RVs."""

import numpy as np
import pandas as pd
from ground import phase
from toi669_inputs import CLOCK, E, P
from toi669_rv import curves, data, fit
from toi669_sky import data as sky
from toi669_sky import project


def wave(t):
    arg = 2 * np.pi * (t - E) / (3 * P)
    return np.column_stack([-np.sin(arg), np.cos(arg)])


def brightness():
    results = []
    for star, cut in [
        (58167571, 1559),
        (58167571, 8063),
        (58167567, 1559),
        (58167570, 1559),
    ]:
        d = sky(star, cut)
        for p, e, h in CLOCK.values():
            d = d[abs(phase(d.t, p, e)) > h / 2 + 0.35]
        t = d.t.to_numpy()
        groups, idx = np.unique(np.floor(t / 10), return_inverse=True)
        rng = np.random.default_rng(2500671)
        for lunar in (False, True):
            op, y = project(d, lunar)
            a = op(wave(t))
            inv = np.linalg.pinv(a)
            b = inv @ y
            resid = y - a @ b
            se = np.array(
                [np.linalg.norm(np.bincount(idx, weights=row * resid)) for row in inv]
            )
            q = np.linalg.qr(a)[0]
            score = q.T @ y
            influence = np.stack([np.bincount(idx, weights=row * y) for row in q.T])
            null = influence @ rng.choice([-1.0, 1.0], size=(len(groups), 20000))
            tail = (1 + sum(np.sum(null**2, axis=0) >= score @ score)) / 20001
            np.testing.assert_allclose(
                inv @ op(wave(t) * 0.001), 0.001 * np.eye(2), atol=1.0e-12
            )
            results.append(
                {
                    "star": star,
                    "cut": cut,
                    "lunar": lunar,
                    "visits": len(t),
                    "blocks": len(groups),
                    "amplitude_ppm": 1e6 * np.linalg.norm(b),
                    "sine_ppm": 1e6 * b[0],
                    "cosine_ppm": 1e6 * b[1],
                    "error_sine_ppm": 1e6 * se[0],
                    "error_cosine_ppm": 1e6 * se[1],
                    "tail": tail,
                }
            )
    return pd.DataFrame(results)


def impact():
    d = data()
    t = d.t.to_numpy()
    blocks = np.r_[0, np.cumsum(np.diff(t) > 50)]
    x, z, _ = curves(d)
    v = np.diag(4 + d.e_RVel.to_numpy() ** 2)
    y = d.RVel.to_numpy()
    rows = []
    for offsets in [False, True]:
        base = np.column_stack([x, np.eye(5)[blocks, 1:]]) if offsets else x
        for k in range(3):
            a = np.column_stack([base, z])
            for harmonic in range(1, k + 1):
                a = np.column_stack([a, wave(E + (t - E) * harmonic)])
            beta, c, delta = fit(a, y, v)
            j = base.shape[1]
            rows.append(
                {
                    "seasons": offsets,
                    "harmonics": k,
                    "c_ms": beta[j],
                    "error_ms": np.sqrt(c[j, j]),
                    "b_ms": beta[2],
                    "chi2": delta,
                }
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    for name, frame in [("ground", brightness()), ("velocity", impact())]:
        frame.to_csv("lines669_" + name + ".csv", index=False, float_format="%.10g")
        print(frame.round(4).to_string(index=False))
