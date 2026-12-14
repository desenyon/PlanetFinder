"""Hipparcos and Tycho fixed-clock tests. Times are already barycentric."""

from pathlib import Path

import numpy as np
import pandas as pd
from independent_flux import E, H, P, hip, phase, raw


def clock():
    # Recover quadratic Var(T_N) = Var(E) + 2 N Cov(E,P) + N^2 Var(P)
    # in minute units from the saved TESS linear fit. No fit to historical flux.
    path = (
        Path(__file__).resolve().parents[2]
        / "results/round2/164767175_repeat_predictions.csv"
    )
    d = pd.read_csv(path)
    a, b, c = np.polyfit(d.cycle, d.formal_minutes**2, 2)
    np.testing.assert_allclose(
        np.polyval([a, b, c], d.cycle), d.formal_minutes**2, atol=1e-8
    )
    return np.array([[c, b / 2], [b / 2, a]])


def read(tycho):
    path = raw / ("tycidx_data" if tycho else "hep.gz.idx_data")
    head = path.read_text().splitlines()[0].split("|")
    assert list(map(int, head[: 3 if tycho else 1])) == (
        [5855, 2286, 1] if tycho else [8152]
    )
    d = pd.read_csv(path, sep="|", skiprows=1, header=None).apply(
        pd.to_numeric, errors="coerce"
    )
    assert len(d) == int(head[3])
    d[0] += 2440000 - 2457000
    assert d[0].between(-9300, -7600).all()
    return d


def shape(x):
    return np.clip(0.5 + (0.5 * H - np.abs(x)) / (0.16 * H), 0, 1)


def fit(y, w, s):
    # Weighted regression with the fitted constant projected out.
    z = s - np.average(s, weights=w)
    info = np.sum(w * z**2)
    if info <= 0:
        return np.nan, np.nan
    amp = np.sum(w * z * y) / info
    resid = y - amp * s
    chi = np.sum(w * (resid - np.average(resid, weights=w)) ** 2)
    return amp, np.sqrt(max(1, chi / (len(w) - 2)) / info)


def test(label, d, col, mask):
    flags = d[12 if d.shape[1] > 4 else 3].astype(int)
    good = ((flags & mask) == 0) & d[col].notna() & (d[col + 1] > 0)
    use = good.copy()
    for k in ["b", "c"]:
        p, e, h = hip[k]
        use &= abs(phase(d[0], p, e)) > h / 2 + 0.25
    t, m, err = d.loc[use, [0, col, col + 1]].to_numpy().T
    # Fit magnitudes. Express fitted small changes as equivalent linear depth.
    scale = np.log(10) / 2.5 * 1e6
    y = (m - np.median(m)) * scale
    w = (err * scale) ** -2
    n = np.rint((t - E) / P).astype(int)
    x = phase(t, P, E)
    hits = abs(x) < H / 2
    s = shape(x)
    a, se = fit(y, w, s)
    injected = fit(y - 1e6 * np.log1p(-187e-6 * s), w, s)[0] - a
    controls = []
    for shift in np.arange(1, 501) * P / 501:
        if min(shift, P - shift) * 24 < 1.16 * H:
            continue
        xx = phase(t, P, E + shift)
        if np.unique(n[abs(xx) < H / 2]).size < max(1, np.unique(n[hits]).size):
            continue
        dep, sig = fit(y, w, shape(xx))
        if np.isfinite(sig):
            controls.append(dep / sig)
    tail = (
        (1 + np.sum(np.array(controls) >= a / se)) / (1 + len(controls))
        if np.isfinite(se) and controls
        else np.nan
    )
    cov = clock()
    A = np.stack([np.ones(len(n)), n], axis=1)
    sigma = np.sqrt(((A @ cov) * A).sum(axis=1))
    offsets = np.random.default_rng(8152).multivariate_normal([0, 0], cov, 4096) @ A.T
    xx = x[None, :] - offsets / 60
    # Keep the actual noise scale and use the same fit for every clock.
    draws = np.array([fit(y, w, z) for z in shape(xx)])
    valid = np.isfinite(draws[:, 1])
    trials = draws[valid]
    repeat = np.mean([len(np.unique(n[abs(dt) < H / 2])) >= 2 for dt in xx])
    baseline = np.average(y[s == 0], weights=w[s == 0])
    signs = [
        np.average(y[(n == i) & hits], weights=w[(n == i) & hits]) > baseline
        for i in np.unique(n[hits])
    ]
    return {
        "sample": label,
        "records": len(d),
        "quality": good.sum(),
        "usable": len(y),
        "hits": hits.sum(),
        "events": len(signs),
        "dimmer": sum(signs),
        "nearest_hr": min(abs(x)),
        "depth_ppm": a,
        "error_ppm": se,
        "injected_ppm": injected,
        "controls": len(controls),
        "tail": tail,
        "min_clock_min": sigma.min(),
        "max_clock_min": sigma.max(),
        "draw_repeat_fraction": repeat,
        "draw_fit_fraction": valid.mean(),
        "draw_median_error_ppm": np.median(trials[:, 1]) if len(trials) else np.nan,
        "draw_positive_3sigma_fraction": np.sum(trials[:, 0] >= 3 * trials[:, 1])
        / len(draws),
    }


if __name__ == "__main__":
    hp, ty = read(False), read(True)
    d = pd.DataFrame(
        [
            test("Hp", hp, 1, 511),
            test("Hp plus single consortium", hp, 1, 508),
            test("Tycho BT", ty, 1, 5),
            test("Tycho VT", ty, 4, 6),
        ]
    )
    d.to_csv("legacy_epochs.csv", index=False, float_format="%.9g")
    print(d.set_index("sample").T.round(4).to_string())
