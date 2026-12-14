"""Fixed, normalized blue absorption-line contrast in HIRES MAKEE C2 spectra."""

import itertools

import numpy as np
import pandas as pd
from astropy.io import fits
from hires_fetch import raw, visits
from scipy.interpolate import CubicSpline
from scipy.signal import correlate

START = np.array([4364, 4418, 4474, 4531, 4590])
INJECT = 187e-6
X = np.arange(828, 3228)
U = (X - X.mean()) / 1200
PIX = np.arange(4056)


def orders(row):
    root = row.koaid[:-5] + "_1_"
    flux, h = fits.getdata(raw / (root + "Flux.fits.gz"), header=True)
    err = fits.getdata(raw / (root + "Err.fits.gz"))
    assert flux.shape == err.shape and flux.shape[1] == 4056
    out = {}
    for k, (y, s) in enumerate(zip(flux, err), start=1):
        if f"WV_0_{k:02d}" not in h or f"WV_4_{k:02d}" not in h:
            continue
        poly = np.fromstring(h[f"WV_0_{k:02d}"] + " " + h[f"WV_4_{k:02d}"], sep=" ")
        if len(poly) != 8 or not np.isfinite(poly).all():
            continue
        start = START[np.argmin(abs(START - poly[0]))]
        if abs(poly[0] - start) > 2:
            continue
        wave = np.polynomial.polynomial.polyval(PIX, poly)
        good = (s > 0) & np.isfinite(y + s) & (y > 0)
        if good[X].mean() < 0.85 or not (np.diff(wave[X]) > 0).all():
            continue
        out[start] = (y.astype(float), good, wave)
    return out


def smooth(y, good):
    # Robust pseudo-continuum from local upper quantiles, used also for injections.
    grid = np.arange(640, 3500, 120)
    values = []
    for x in grid:
        keep = good & (abs(PIX - x) < 100)
        values.append(np.percentile(y[keep], 93) if sum(keep) > 60 else np.nan)
    use = np.isfinite(values)
    if use.sum() < 16:
        raise ValueError("insufficient continuum")
    coeff = np.polynomial.Polynomial.fit(grid[use], np.array(values)[use], 4)
    return coeff(PIX)


def normalized(spec, amplitude=0):
    y, g, w = spec
    cont = smooth(y, g)
    if amplitude:
        y = (y - amplitude * cont) / (1 - amplitude)
        cont = smooth(y, g)
    n = y / np.maximum(1, cont)
    return n, g & (n < 1.25) & (n > 0.05), w


def estimate(spec, template, amplitude=0):
    y, ok, wave = normalized(spec, amplitude)
    z, g, wt = template
    # Recover integer offsets without assuming that the MAKEE wavelength scale
    # is precise enough for a line-profile comparison.
    a, b = [
        np.where(v[X], np.clip(u[X] - 0.85, -0.5, 0.2), 0) for u, v in [(y, ok), (z, g)]
    ]
    lags = np.arange(-70, 71)
    lag = lags[
        np.argmax(correlate(a - a.mean(), b - b.mean(), mode="full")[len(a) - 1 + lags])
    ]
    spline = CubicSpline(PIX[g], z[g])
    keep = ok[X].copy()
    for i in range(5):
        q = X - lag
        idx = np.rint(q).astype(int)
        if abs(lag) > 70:
            return None
        good = keep & g[idx] & g[idx - 1] & g[idx + 1]
        if good.sum() < 1500:
            return None
        t = spline(q)
        grad = spline(q, 1)
        curv = spline(q, 2)
        design = np.column_stack(
            [t, U * t, U**2 * t, U**3 * t, t - 1, grad, U * grad, curv]
        )
        coeff = np.linalg.lstsq(design[good], y[X][good], rcond=None)[0]
        delta = y[X] - design @ coeff
        sd = 1.4826 * np.median(abs(delta[good] - np.median(delta[good])))
        if i >= 1:
            keep &= abs(delta) < 5 * sd
        if i != 4:
            lag -= np.clip(coeff[5] / coeff[0], -0.6, 0.6)
    if sd > 0.08 or coeff[0] < 0.5:
        return None
    velocity = np.median((wave[X] / np.interp(q, PIX, wt) - 1) * 299792.458)
    return coeff[4] / coeff[0], sd, velocity, int(good.sum())


def extract(d, idx):
    # Fixed reference visit outside every predicted window. No reference data
    # are counted again among held-out dates.
    template = {k: normalized(v) for k, v in orders(d.loc[idx]).items()}
    assert len(template) == 5
    rows = []
    for row in d[(d.control | d.hit) & (d.index != idx)].itertuples():
        if not row.available:
            continue
        spectra = orders(row)
        for start, spec in spectra.items():
            ans = estimate(spec, template[start])
            if ans is None:
                continue
            contrast, sd, vel, n = ans
            change = np.nan
            if row.hit:
                sim = estimate(spec, template[start], INJECT)
                if sim is not None:
                    change = (sim[0] - contrast) * 1e6
            rows.append(
                {
                    "key": row.Index,
                    "start": start,
                    "pixels": n,
                    "scatter": sd,
                    "vel": vel,
                    "contrast": contrast * 1e6,
                    "change": change,
                }
            )
    return pd.DataFrame(rows)


def compare(d, m):
    flags = m.groupby("key").size()
    good = d.loc[flags[flags >= 3].index].copy()
    # Require at least one usable order on each side of 4500 Å.
    valid = m.groupby("key").start.agg(["min", "max"])
    good = good[
        good.index.isin(valid[(valid["min"] < 4474) & (valid["max"] >= 4474)].index)
    ]
    tests = good[good.hit]
    assert len(tests) == 3 and tests.epoch.nunique() == 3
    controls = good[good.control]
    matched = []
    window = []
    for key, r in tests.iterrows():
        pool = controls[controls.year == r.year]
        score = (
            ((pool.berv - r.berv) / 10) ** 2
            + ((pool.airmass - r.airmass) / 0.25) ** 2
            + ((pool.mjd - r.mjd) / 45) ** 2
        )
        sub = score.nsmallest(8).index
        assert len(sub) >= 5
        matched.append(sub)
        run = m[m.key == key]
        window.append(
            {
                "koaid": r.koaid,
                "epoch": r.epoch,
                "minutes": r["dt"] * 60,
                "exp_sec": r.exptime,
                "orders": len(run),
                "controls": len(sub),
                "max_airmass_delta": max(abs(pool.loc[sub].airmass - r.airmass)),
                "max_berv_delta_kms": max(abs(pool.loc[sub].berv - r.berv)),
                "median_scatter": run.scatter.median(),
            }
        )
    rows = []
    for case, t in [
        ("all", m),
        ("blue", m[m.start < 4474]),
        ("redder", m[m.start >= 4474]),
    ]:
        per = t.groupby("key").contrast.median()
        injected = t.assign(sim=t.contrast + t.change).groupby("key").sim.median()
        observed = []
        null = []
        for j, (key, sub) in enumerate(zip(tests.index, matched)):
            c = per.loc[sub]
            base = c.median()
            diff = per.loc[key] - base
            window[j][case + "_ppm"] = diff
            window[j][case + "_injected_change_ppm"] = injected.loc[key] - per.loc[key]
            observed.append(diff)
            null.append((c - base).to_numpy())
        ctrl = np.mean(list(itertools.product(*null)), axis=1)
        avg = np.mean(observed)
        rows.append(
            {
                "case": case,
                "valid_visits": len(good),
                "contrast_ppm": avg,
                "positive": sum(x > 0 for x in observed),
                "triples": len(ctrl),
                "control_sd_ppm": ctrl.std(ddof=1),
                "upper_tail": (1 + sum(ctrl >= avg)) / (1 + len(ctrl)),
                "median_injected_ppm": (
                    injected.loc[tests.index] - per.loc[tests.index]
                ).median(),
            }
        )
    return pd.DataFrame(window), pd.DataFrame(rows)


def summarize(d, ref):
    idx = d.index[d.koaid == ref].item()
    assert d.control[idx] and not d.hit[idx]
    m = extract(d, idx)
    windows, stats = compare(d, m)
    for frame in [windows, stats]:
        frame.insert(0, "reference", ref)
    # Empirical checks of the wavelength solution using relative apparent shifts.
    ctrl = m[m.key.isin(d.index[d.control])]
    err = ctrl.groupby("key").vel.median() + d.berv - d.berv[idx]
    stats["wavelength_mad_kms"] = 1.4826 * (err - err.median()).abs().median()
    stats["median_control_residual"] = ctrl.scatter.median()
    stats["C2_pairs"] = d.available.sum()
    return windows, stats


def run():
    d = visits()
    refs = ["HI.20191020.39879.fits", "HI.20190819.50330.fits"]
    tables = [summarize(d, ref) for ref in refs]
    for suffix, results in zip(["windows", "contrast"], zip(*tables)):
        z = pd.concat(results, ignore_index=True)
        print(z.round(4).to_string(index=False))
        z.to_csv("hires_" + suffix + ".csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
