"""Test the fixed Gaia secondary prediction with the HIRES and ESPRESSO pixels."""

import numpy as np
import pandas as pd
from independent_flux import E, P
from scipy.interpolate import CubicSpline
from track_spectra import espresso, hires

FRACTION = 0.0576


def speeds(t, shift=0):
    return 40 - 30 * np.sin(2 * np.pi * ((t - E) / P + shift))


def add_lines(x, y, t, fraction, shift):
    if fraction == 0:
        return y
    # Fraction of the local continuum, on the normalized, primary-aligned grid.
    base = y.mean(axis=0)
    shifted = CubicSpline(x, base, extrapolate=False)(x - speeds(t, shift)[:, None])
    return y + fraction * np.nan_to_num(shifted - base)


def products(x, y, t, pad, shift):
    # Project nuisance terms separately for each band and exposure, then
    # subtract stationary structure (the time mean) in both data and model.
    u = x[pad:-pad]
    v = speeds(t, shift)
    ref = CubicSpline(x, y.mean(axis=0), extrapolate=False)
    a = (u - u.mean()) / np.ptp(u)
    design = np.column_stack(
        [
            np.ones_like(u),
            a,
            a**2,
            ref(u),
            a * ref(u),
            ref(u, 1),
            a * ref(u, 1),
            ref(u, 2),
        ]
    )
    q = np.linalg.qr(design)[0]

    def clean(b):
        return b - (b @ q) @ q.T

    data = clean(y[:, pad:-pad])
    template = clean(ref(u - v[:, None]))
    assert np.isfinite(data + template).all()
    # Cross terms suffice to recompute the mean exactly for each bootstrap.
    return data @ template.T, template @ template.T


def sums(m, counts):
    # sum w_i x_i y_i - (sum w_i x_i)(sum w_j y_j)/sum w
    return counts @ np.diag(m) - np.sum((counts @ m) * counts, axis=1) / np.maximum(
        1, counts.sum(axis=1)
    )


def experiment(
    name, blocks, insert=0, inject_shift=0, test_shift=0, band="all", draws=10000
):
    rng = np.random.default_rng(815219)
    blocks = [b for b in blocks if band in ["all", b[0]]]
    times = np.unique(np.concatenate([b[1] for b in blocks]))

    def night(t):
        return np.floor(t - (0.5 if name == "HIRES" else 0))

    nights = np.unique(night(times))
    n = len(nights)
    draws_array = rng.multinomial(n, np.full(n, 1 / n), draws)
    mult = np.vstack([np.ones(n), 1 - np.eye(n), draws_array])
    num = np.zeros(len(mult))
    den = np.zeros(len(mult))
    contrib = np.zeros(n)
    for _, t, x, y, pad in blocks:
        which = np.searchsorted(nights, night(t))
        spec = add_lines(x, y, t, insert, inject_shift)
        a, b = products(x, spec, t, pad, test_shift)
        counts = mult[:, which]
        num += sums(a, counts)
        den += sums(b, counts)
        # Per-night contributions for a sign flip check of the null.
        cross = a - a.mean(axis=0) - a.mean(axis=1)[:, None] + a.mean()
        np.add.at(contrib, which, np.diag(cross))
    assert np.all(den > 0)
    np.testing.assert_allclose(contrib.sum(), num[0], rtol=1e-7, atol=1e-8)
    estimate = num / den
    fit = estimate[0]
    boot = estimate[1 + n :]
    leave = estimate[1 : n + 1]
    low, high = np.quantile(boot, [0.025, 0.975])
    null = rng.choice([-1, 1], size=(draws, n)) @ contrib
    return {
        "instrument": name,
        "band": band,
        "visits": len(times),
        "nights": n,
        "order_visits": sum(len(b[1]) for b in blocks),
        "injected": insert,
        "inject_phase": inject_shift,
        "test_phase": test_shift,
        "flux": fit,
        "bootstrap_sd": boot.std(ddof=1),
        "low": low,
        "high": high,
        "tail": (1 + (null >= num[0]).sum()) / (draws + 1),
        "leave_low": leave.min(),
        "leave_high": leave.max(),
    }


def run():
    main = []
    trial = []
    for name, get in [("ESPRESSO", espresso), ("HIRES", hires)]:
        blocks = list(get())
        print(name, [len(t) for _, t, _, _, _ in blocks], flush=True)
        for band in ["all", "blue", "redder"]:
            main.append(experiment(name, blocks, band=band))
        for phase in [0.25, 0.5, 0.75]:
            main.append(experiment(name, blocks, test_shift=phase))
        for f in [0.000187, 0.001, 0.01, FRACTION]:
            trial.append(experiment(name, blocks, insert=f))
        for phase in [0, 0.5]:
            trial.append(
                experiment(
                    name, blocks, insert=FRACTION, inject_shift=0.5, test_shift=phase
                )
            )
        print(pd.DataFrame(main[-6:]).round(7).to_string(index=False), flush=True)
        print(pd.DataFrame(trial[-6:]).round(7).to_string(index=False), flush=True)
    pd.DataFrame(main).to_csv("optical_track.csv", index=False, float_format="%.9g")
    pd.DataFrame(trial).to_csv(
        "optical_track_recovery.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    run()
