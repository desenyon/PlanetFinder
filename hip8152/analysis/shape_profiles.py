"""Measure line asymmetry, curvature and H-alpha changes in TOI-669 HIRES spectra."""

import numpy as np
import pandas as pd
from astropy.io import fits
from hires_lines import PIX, START, U, X, normalized
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate
from shape_fetch import inventory, path
from toi669_inputs import CLOCK, E, P
from toi669_rv import curves, data, fit

C = 299792.458


def orders(row, ccd):
    file = path(row, ccd)
    if not file.exists():
        return
    flux, h = fits.getdata(file, header=True)
    assert h["KOAID"] == row.koaid and flux.shape[1] == 4056
    for j, y in enumerate(flux.astype(float), 1):
        if f"WV_0_{j:02d}" not in h or f"WV_4_{j:02d}" not in h:
            continue
        coeff = np.fromstring(h[f"WV_0_{j:02d}"] + " " + h[f"WV_4_{j:02d}"], sep=" ")
        if len(coeff) != 8 or not np.all(np.isfinite(coeff)):
            continue
        wave = np.polynomial.polynomial.polyval(PIX, coeff)
        if np.any(np.diff(wave) <= 0):
            continue
        yield wave, y


def blue(row):
    out = {}
    for w, y in orders(row, 1):
        band = START[np.argmin(abs(w[0] - START))]
        good = np.isfinite(y) & (y > 0)
        if abs(w[0] - band) > 2 or good[X].mean() < 0.95:
            continue
        z = normalized((y, good, w))
        if z[1][X].mean() > 0.90:
            out[band] = z
    return out


def alpha(row):
    for wave, y in orders(row, 3):
        if not (wave.min() < 6553 and wave.max() > 6576):
            continue
        x = wave - 6564.61
        valid = (y > 0) & np.isfinite(y)
        if valid[abs(x) < 11].mean() < 0.97:
            continue
        # Locate the broad vacuum H-alpha core rather than a single bad pixel.
        n = np.median(y[valid & (abs(x) > 6) & (abs(x) < 10)])
        z = gaussian_filter1d(np.where(valid, np.clip(y / n, 0, 2), 1), 7)
        near = abs(x) < 3
        k = np.flatnonzero(near)[np.argmin(z[near])]
        if abs(x[k]) > 2.7 or not 0.12 < z[k] < 0.78:
            continue
        off = x - x[k]
        cont = valid & (abs(off) > 5) & (abs(off) < 8)
        core = valid & (abs(off) < 0.8)
        slope = np.polynomial.polynomial.polyfit(off[cont], y[cont], 1)
        a = y[core] / np.polynomial.polynomial.polyval(off[core], slope)
        return np.median(a)
    return np.nan


def profile(obs, ref):
    y, ok, w = obs
    z, g, wt = ref
    a, b = [
        np.where(mask[X], np.clip(u[X] - 0.85, -0.5, 0.2), 0)
        for u, mask in [(y, ok), (z, g)]
    ]
    corr = correlate(a - a.mean(), b - b.mean(), mode="full")
    shifts = np.arange(-70, 71)
    lag = shifts[np.argmax(corr[len(X) - 1 + shifts])]
    template = CubicSpline(PIX[g], z[g])
    keep = ok[X].copy()
    # The odd component is the flux difference between copies of the
    # spectrum shifted to opposite limbs at +/- 3 km/s. Fit a free translation
    # too, so a genuine shift is not interpreted as a shape change.
    delta = 3 / (C * np.median(np.diff(np.log(wt[X]))))
    for i in range(5):
        q = X - lag
        j = np.rint(q).astype(int)
        good = keep & np.logical_and.reduce([g[j + n] for n in range(-4, 5)])
        if good.sum() < 1500:
            return None
        t = template(q)
        grad = template(q, 1)
        skew = (template(q - delta) - template(q + delta)) / 2
        design = np.column_stack(
            [t, U * t, U**2 * t, U**3 * t, t - 1, grad, U * grad, template(q, 2), skew]
        )
        op = np.linalg.pinv(design[good])
        beta = op @ y[X][good]
        res = y[X] - design @ beta
        sd = 1.4826 * np.median(abs(res[good] - np.median(res[good])))
        if i >= 1:
            keep &= abs(res) < 5 * sd
        if abs(beta[0]) < 0.5:
            return None
        if i < 4:
            lag -= np.clip(beta[5] / beta[0], -0.6, 0.6)
    if sd > 0.08:
        return None
    # Independent, observed-spectrum injection at fixed mask and alignment.
    # This is a shape sensitivity check, not a starspot simulation.
    step = 3 / (C * np.median(np.diff(np.log(w[X]))))
    source = CubicSpline(PIX[ok], y[ok])
    injection = (source(X - step) - source(X + step)) / 2
    gain = (op @ injection[good])[-1] / beta[0]
    return [beta[4] / beta[0], beta[7] / beta[0], beta[8] / beta[0], gain]


def measure(d):
    visits = [(row, blue(row), alpha(row)) for row in d.itertuples()]
    # Use the first C2 exposure with all five orders. Exclude that epoch
    # from all template comparisons.
    reference = next((row.Index, s) for row, s, _ in visits if len(s) == len(START))
    records = []
    for row, s, h in visits:
        out = {
            "idx": row.Index,
            "t": row.t,
            "night": row.night,
            "block": row.block,
            "alpha": h,
            "orders": len(s),
        }
        r = []
        if row.Index != reference[0]:
            for k, v in s.items():
                val = profile(v, reference[1][k])
                if val is not None:
                    r.append(val)
        if len(r) >= 3:
            out["contrast"], out["curvature"], out["skew"], out["gain"] = np.median(
                r, axis=0
            )
        records.append(out)
    print("Reference", d.loc[reference[0], "koaid"])
    return pd.DataFrame(records).set_index("idx")


def regress(m):
    rows = []
    rng = np.random.default_rng(2500669)
    for key in ["contrast", "curvature", "skew", "alpha"]:
        sub = m.dropna(subset=[key])
        y = sub[key].to_numpy()
        sn, blocks = np.unique(sub.block, return_inverse=True)
        s = np.eye(len(sn))[blocks]
        q = np.linalg.qr(s)[0]
        centered = y - q @ (q.T @ y)
        t = sub.t.to_numpy()
        if len(t) - len(sn) < 6:
            print("Insufficient", key, len(t))
            continue
        _, g = np.unique(sub.night, return_inverse=True)
        flips = rng.choice([-1.0, 1.0], size=(1 + max(g), 50000))
        for name, p in [("c", P), ("3c", 3 * P), ("4c", 4 * P), ("b", CLOCK["b"][0])]:
            angle = 2 * np.pi * (t - (CLOCK["b"][1] if name == "b" else E)) / p
            u = np.column_stack([-np.sin(angle), np.cos(angle)])
            a = u - q @ (q.T @ u)
            basis = np.linalg.qr(a)[0]
            components = np.stack(
                [np.bincount(g, weights=v * centered) for v in basis.T]
            )
            null = components @ flips
            obs = basis.T @ centered
            tail = (1 + sum(np.sum(null**2, axis=0) >= obs @ obs - 1e-18)) / (
                1 + null.shape[1]
            )
            op = np.linalg.pinv(a)
            coef = op @ centered
            err = centered - a @ coef
            cov = op @ op.T * (err @ err) / (len(t) - len(sn) - 2)
            rows.append(
                {
                    "index": key,
                    "clock": name,
                    "visits": len(t),
                    "seasons": len(sn),
                    "sine": coef[0],
                    "sine_error": np.sqrt(cov[0, 0]),
                    "cosine": coef[1],
                    "tail": tail,
                    "adjusted": min(1.0, 16 * tail),
                }
            )
    return pd.DataFrame(rows)


def effect(m):
    d = data()
    x, z, _ = curves(d)
    rows = []
    for mode in ["skew", "all", "alpha"]:
        keys = ["skew", "contrast", "curvature"] if mode == "all" else [mode]
        g = m.dropna(subset=keys)
        if len(g) < 20:
            continue
        j = g.index
        h = g[keys].to_numpy()
        h = (h - h.mean(axis=0)) / h.std(axis=0)
        v = np.diag(d.e_RVel.to_numpy()[j] ** 2 + 4)
        y = d.RVel.to_numpy()[j]
        s = np.eye(5)[g.block][:, 1:]
        for flag, base in [
            (False, np.column_stack([x[j], s])),
            (True, np.column_stack([x[j], s, h])),
        ]:
            # Drop empty season columns if a detector order is missing.
            keep = np.linalg.norm(base, axis=0) > 0
            design = np.column_stack([base[:, keep], z[j]])
            if np.linalg.matrix_rank(design) < design.shape[1]:
                continue
            b, c, _ = fit(design, y, v)
            rows.append(
                {
                    "indicator": mode,
                    "included": flag,
                    "visits": len(j),
                    "Kb_ms": b[2],
                    "Kc_ms": b[-1],
                    "se_c": np.sqrt(c[-1, -1]),
                }
            )
    return pd.DataFrame(rows)


def replicate(m, primary):
    # These date ranges were absent from the first shape fit. The predicted
    # waveform and one-sided test are fixed in the cycle 25 checkpoint.
    date = primary.koaid.str[3:11]
    late = date.between("20200606", "20201031") | (date >= "20210620")
    rows = []
    first = regress(m[~late])
    score = first[(first["index"] == "curvature") & (first.clock == "3c")].iloc[0]
    np.testing.assert_allclose(
        [score.sine, score.cosine], [-0.022854, -0.012301], atol=5.0e-7
    )
    for label, selection in [("initial", ~late), ("delayed", late)]:
        frame = m.loc[selection].dropna(subset=["curvature"])
        if len(frame) < 4:
            continue
        t = frame.t.to_numpy()
        y = frame.curvature.to_numpy()
        angle = 2 * np.pi * (t - E) / (3 * P)
        model = 0.022854 * np.sin(angle) - 0.012301 * np.cos(angle)
        s = pd.get_dummies(frame.block, dtype=float).to_numpy()
        q = np.linalg.qr(s)[0]
        a = model - q @ (q.T @ model)
        b = y - q @ (q.T @ y)
        k = (a @ b) / (a @ a)
        noise = b - k * a
        df = len(y) - s.shape[1] - 1
        se = np.sqrt((noise @ noise) / (df * (a @ a)))
        _, g = np.unique(frame.night, return_inverse=True)
        terms = np.bincount(g, weights=a * b / (a @ a))
        signs = np.random.default_rng(2500670).choice(
            [-1.0, 1.0], size=(len(terms), 100000)
        )
        tail = (1 + np.sum(terms @ signs >= k - 1e-12)) / 100001
        rows.append(
            {
                "sample": label,
                "visits": len(y),
                "seasons": s.shape[1],
                "scale": k,
                "error": se,
                "tail": tail if label == "delayed" else np.nan,
                "median_gain": frame.gain.median(),
            }
        )
    return first, pd.DataFrame(rows)


if __name__ == "__main__":
    visits = inventory()
    primary = visits.query("deckname=='C2'")
    m = measure(primary)
    count = (
        m.groupby("block")
        .agg(
            visits=("t", "size"),
            usable_blue=("skew", "count"),
            usable_alpha=("alpha", "count"),
            median_gain=("gain", "median"),
        )
        .reset_index()
    )
    first, repeat = replicate(m, primary)
    for label, result in [
        ("coverage", count),
        ("activity", regress(m)),
        ("sensitivity", effect(m)),
        ("initial", first),
        ("replication", repeat),
    ]:
        print(result.round(6).to_string(index=False))
        result.to_csv("lines669_" + label + ".csv", index=False, float_format="%.10g")
