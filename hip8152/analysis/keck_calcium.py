"""Season-demeaned calcium checks at four fixed periods for TOI-669."""

import numpy as np
import pandas as pd
from toi669_inputs import CLOCK, P
from toi669_rv import curves, data, fit


def season_matrix(blocks):
    return np.eye(1 + max(blocks))[blocks]


def analyze():
    d = data()
    t = d.t.to_numpy()
    season = np.r_[0, np.cumsum(np.diff(t) > 50)]
    index = d.SHK.to_numpy()
    good = np.isfinite(index)
    assert np.allclose(pd.to_numeric(d.e_SHK[good]), 0.001)
    center = np.array([np.nanmedian(index[season == i]) for i in season])
    deviation = index - center
    mad = 1.4826 * np.nanmedian(abs(deviation))
    rows = []
    for mode, use in [("all", good), ("clipped", good & (abs(deviation) <= 4 * mad))]:
        h = index[use]
        s = season_matrix(season[use])
        q = np.linalg.qr(s)[0]
        a = h - q @ (q.T @ h)
        nights, g = np.unique(d.night[use], return_inverse=True)
        rng = np.random.default_rng(23669)
        flips = rng.choice([-1.0, 1.0], size=(len(nights), 50000))
        # Two-quadrature score, projected off the fixed seasonal offsets.
        # Nightly signs retain visits on the same UTC date together.
        for label, period in [
            ("c", P),
            ("3c", 3 * P),
            ("4c", 4 * P),
            ("b", CLOCK["b"][0]),
        ]:
            angle = 2 * np.pi * (t[use] - CLOCK["c"][1]) / period
            design = np.column_stack([np.cos(angle), np.sin(angle)])
            basis = design - q @ (q.T @ design)
            ortho = np.linalg.qr(basis)[0]
            score = ortho.T @ a
            comp = np.stack([np.bincount(g, weights=v * a) for v in ortho.T])
            null = comp @ flips
            obs = score @ score
            p = (1 + np.sum(np.sum(null**2, axis=0) >= obs - 1.0e-15)) / (
                1 + null.shape[1]
            )
            # Check both quadratures using a dimensionless synthetic S-index change.
            op = np.linalg.pinv(basis)
            amp = np.linalg.norm(op @ a)
            np.testing.assert_allclose(
                op @ (basis @ np.array([0.003, -0.002])), [0.003, -0.002], atol=1e-12
            )
            rows.append(
                {
                    "sample": mode,
                    "clock": label,
                    "period": period,
                    "n": len(h),
                    "nights": len(nights),
                    "mad": mad,
                    "amplitude": amp,
                    "tail": p,
                    "adjusted": min(4 * p, 1.0),
                }
            )
    return pd.DataFrame(rows)


def velocity():
    d = data()
    x, z, _ = curves(d)
    t = d.t.to_numpy()
    block = np.r_[0, np.cumsum(np.diff(t) > 50)]
    a = d.SHK.to_numpy()
    ok = np.isfinite(a)
    # A starspot could correlate with activity or its derivative. A
    # same-time index tests only the former.
    x = np.column_stack([x, season_matrix(block)[:, 1:]])[ok]
    s = a[ok]
    s = (s - s.mean()) / s.std()
    y = d.RVel.to_numpy()[ok]
    noise = np.diag(d.e_RVel.to_numpy()[ok] ** 2 + 4)
    rows = []
    for label, design in [("without", x), ("with", np.column_stack([x, s]))]:
        b, c, _ = fit(np.column_stack([design, z[ok]]), y, noise)
        rows.append(
            {
                "model": label,
                "n": len(y),
                "Kc_ms": b[-1],
                "se_c": np.sqrt(c[-1, -1]),
                "Kb_ms": b[2],
                "se_b": np.sqrt(c[2, 2]),
                "s_ms": b[-2] if label == "with" else np.nan,
                "s_error": np.sqrt(c[-2, -2]) if label == "with" else np.nan,
            }
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    for key, frame in [("calcium", analyze()), ("sindex", velocity())]:
        frame.to_csv("keck669_" + key + ".csv", index=False, float_format="%.10g")
        print(frame.round(6).to_string(index=False))
