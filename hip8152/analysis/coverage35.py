"""Signed depth tests on the CHEOPS survey. No phase, width or period optimization."""

import numpy as np
import pandas as pd
from coverage35_inputs import eclipse_windows, inventory, lightcurve
from toi669_inputs import shape


def fit(data, clock, level, quadratic=False):
    start, t, y, err, r, bg = data
    p, e, h = clock
    z = shape(t, clock)
    inside = z > 0
    if inside.sum() < 10 or (~inside).sum() < 30:
        return
    cycles = np.rint((t - e) / p).astype(int)
    dt = (t - (e + p * cycles)) * 24
    orbit = (t - start) * 1440 / 98.77
    blocks = np.floor(orbit).astype(int)
    bracketed = []
    for k in np.unique(cycles[inside]):
        use = cycles == k
        if (
            np.sum(use & inside) >= 10
            and np.sum(use & (dt < -h / 2)) >= 10
            and np.sum(use & (dt > h / 2)) >= 10
            and len(np.unique(blocks[use & inside])) >= 2
        ):
            bracketed.append(k)
    if not bracketed:
        return
    x = (t - np.mean(t)) * 24
    cols = [
        np.ones(len(t)),
        x,
        bg - np.median(bg),
        np.sin(r),
        np.cos(r),
        np.sin(2 * r),
        np.cos(2 * r),
    ]
    if quadratic:
        cols.append(x * x)
    design = np.column_stack([*cols, -z])
    scale = np.median(y)
    flux = (y / scale - 1) * 1e6
    sigma = err / scale * 1e6
    op = np.linalg.pinv(design / sigma[:, None]) / sigma
    if abs(op[-1] @ (-z) - 1) > 1e-7:
        return
    beta = op @ flux
    residual = flux - design @ beta
    formal = np.linalg.norm(op[-1] * sigma) * max(
        1, np.std(residual / sigma, ddof=design.shape[1])
    )
    errors = []
    for shift in (0.0, 0.5):
        group = np.floor(orbit + shift).astype(int)
        n = len(np.unique(group))
        if n < 2:
            continue
        parts = np.bincount(group, weights=residual * op[-1])
        errors.append(np.linalg.norm(parts) * np.sqrt(n / (n - 1)))
    injected = (y * (1 - z * level / 1e6) / scale - 1) * 1e6
    return {
        "events": "|".join(map(str, bracketed)),
        "depth": beta[-1],
        "formal": formal,
        "cluster": max(errors),
        "gain": (op[-1] @ injected - beta[-1]) / level,
    }


def controls(data, clock, level):
    start, t, *other = data
    p, e, h = clock
    outside = shape(t, clock) == 0
    blank = (start, t[outside], *(a[outside] for a in other))
    # Span the visit or a complete period, whichever is shorter.
    centers = np.linspace(t.min(), min(t.max(), t.min() + p), 65, endpoint=False)
    centers = centers[np.abs((centers - e + p / 2) % p - p / 2) * 24 >= h]
    vals = []
    for c in centers:
        alt = fit(blank, (p, c, h), level)
        if alt:
            vals.append(alt["depth"])
    return len(vals), np.std(vals, ddof=1) if len(vals) >= 4 else np.nan


def combine(tab):
    y = tab.depth.to_numpy()
    w = tab.error.to_numpy() ** -2
    noise = sum(w) ** -0.5
    w = w / sum(w)
    depth = w @ y
    err = max(noise, np.std(y, ddof=1) / np.sqrt(len(y))) if len(y) > 1 else noise
    epochs = {k for items in tab.events for k in items.split("|")}
    return {
        "n": len(tab),
        "epochs": len(epochs),
        "depth": depth,
        "error": err,
        "z": depth / err,
        "expected_z": tab.ppm.iloc[0] / err,
        "leave_min": min((depth - w * y) / (1 - w)) if len(y) > 1 else np.nan,
        "positive": sum(y > 0),
        "max_weight": max(w),
        "gain": w @ tab.gain.to_numpy(),
    }


def analyze(tests, inputs, x, planets, prefix):
    """Apply identical selection, masks, fits and uncertainties to a distinct inventory."""
    counts = []
    rows = []
    for tic, group in inputs.groupby("tic"):
        windows = list(eclipse_windows(x, planets, tic))
        assert windows
        seen = set()
        for obs in group.itertuples():
            t, good, keep, data = lightcurve(obs, windows)
            assert not seen.intersection(t)
            seen.update(t)
            for s in tests[tests.tic == tic].itertuples():
                clock = (s.p, s.t0, s.h)
                hit = shape(t, clock) > 0
                if not hit.any():
                    continue
                idn = {
                    "tic": tic,
                    "target": s.target,
                    "group": s.group,
                    "p": s.p,
                    "ppm": s.ppm,
                    "obs": obs.obs_id,
                }
                count = dict(
                    **idn,
                    sep_arcsec=obs.sep,
                    total=len(t),
                    good=sum(good),
                    kept=sum(keep),
                    inside=sum(hit),
                    retained=sum(hit & keep),
                    primary=False,
                )
                counts.append(count)
                result = fit(data, clock, s.ppm)
                if result is None:
                    continue
                count["primary"] = True
                num, sd = controls(data, clock, s.ppm)
                for mode, fitrow in [
                    ("linear", result),
                    ("quadratic", fit(data, clock, s.ppm, True)),
                ]:
                    assert fitrow is not None
                    rows.append(
                        dict(
                            **idn,
                            mode=mode,
                            **fitrow,
                            shift_count=num,
                            shift_sd=sd,
                            error=max(fitrow["formal"], fitrow["cluster"], sd),
                        )
                    )
    fits = pd.DataFrame(rows)
    keys = ["tic", "target", "group", "p", "ppm", "mode"]
    joint = pd.DataFrame(
        [
            dict(**dict(zip(keys, key)), **combine(tab))
            for key, tab in fits.groupby(keys)
        ]
    )
    for tag, tab in [
        ("visits", pd.DataFrame(counts)),
        ("fits", fits),
        ("joint", joint),
    ]:
        print(tag, len(tab), tab.tic.nunique())
        tab.to_csv(prefix + tag + ".csv", index=False, float_format="%.12g")
    print(
        joint.query("mode=='linear'").nlargest(8, "z").round(2).to_string(index=False)
    )


if __name__ == "__main__":
    analyze(*inventory(), "coverage35_")
