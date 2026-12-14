"""Prepare iodine-free Keck orders and an empirical library in the FEROS rest frame."""

import csv

import numpy as np
import pandas as pd
from astropy.io import fits
from extra669_inputs import REF, raw
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate
from shape_fetch import check, inventory
from shape_profiles import orders
from toi669_feros import read
from toi669_inputs import check as verify

C = 299792.458
DX = 1.25
PAD = 120
VEL = DX * np.arange(-PAD, PAD + 1)
CORE = np.arange(-960, 961) * DX
FULL = np.arange(-960 - PAD, 961 + PAD) * DX
BANDS = [4404, 4459, 4516, 4574, 4633, 4694, 4757, 4821]
DOPPLER = [
    5080,
    5150,
    5220,
    5430,
    5500,
    5570,
    5640,
    5710,
    5780,
    5850,
    5920,
    5990,
    6060,
    6130,
]
SEARCH = ["tau", "HD192310", "hd85512_harps", "GJ887"]
INJECT = ["HD20794", "hd40307_harps", "gj581_harps", "gj699_harps"]
NAMES = SEARCH + INJECT


def load():
    raw.mkdir(exist_ok=True)
    for name in ["comparison.tsv", "moving669.tsv", "toi669.tsv"]:
        with open(name) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["file"].split(".")[0] in NAMES or row["file"] == REF:
                    verify(row)


def air(w):
    s = (1.0e4 / w) ** 2
    return w / (1.0 + 1.0e-8 * (5792105.0 / (238.0185 - s) + 167917.0 / (57.362 - s)))


def shape(y):
    """Local fractional line structure with the slowly varying blaze removed."""
    y = np.clip(y / np.median(y), 0.01, 1.85)
    cont = gaussian_filter1d(y, 56)
    return np.clip(y / np.maximum(cont, 0.2), 0.05, 1.6) - 1


def reference():
    x, y, _ = read(REF)
    return x / 1000.0, y


def profile(x, y, mid, shift=0.0, blur=0.0):
    u = C * np.log(mid) + FULL + shift
    a, b = np.searchsorted(x, [u[0] - 100, u[-1] + 100])
    yy = y[a:b]
    xx = x[a:b]
    ok = np.isfinite(yy) & (yy > 0)
    if ok.mean() < 0.92 or xx[ok][0] > u[0] or xx[ok][-1] < u[-1]:
        raise ValueError(f"Insufficient reference at {mid}")
    z = shape(np.interp(u, xx[ok], yy[ok]))
    return gaussian_filter1d(z, blur / DX) if blur else z


def peak(a, b, steps):
    # Positive peak means a's lines lie to the red of b's.
    assert len(a) == len(b) and len(a) % 2 == 1
    n = len(a) // 2
    r = correlate(a, b, mode="same")[n - steps : n + steps + 1] / (
        np.linalg.norm(a) * np.linalg.norm(b)
    )
    j = r.argmax()
    if not 0 < j < len(r) - 1:
        return np.nan, 0.0
    frac = 0.5 * (r[j - 1] - r[j + 1]) / (r[j - 1] + r[j + 1] - 2 * r[j])
    return (j - steps + frac) * DX, r[j]


def library():
    load()
    primary = reference()
    centers = BANDS + DOPPLER
    guide = np.array([profile(*primary, k, blur=0.9) for k in centers])
    spectra = []
    rows = []
    for name in NAMES:
        h = fits.getheader(raw / (name + ".fits"))
        d = fits.getdata(raw / (name + ".fits"), 1)[0]
        assert h["SPECSYS"] == "BARYCENT"
        w = d["WAVE"].astype(float)
        y = d["FLUX"].astype(float)
        if name.endswith("_harps"):
            assert h["INSTRUME"] == "HARPS" and h["SPEC_RES"] == 115000
        else:
            assert h["INSTRUME"] == "ESPRESSO" and h["SPEC_RES"] == 140000
            w = air(w)
            y[d["QUAL"] != 0] = np.nan
        x = C * np.log(w)
        assert np.all(np.diff(x) > 0)
        blur = C / 2.35482 * np.sqrt(55000.0**-2 - h["SPEC_RES"] ** -2)
        shifts = []
        for k, r in zip(BANDS, guide):
            v, cc = peak(profile(x, y, k, blur=blur), r, 200)
            if cc > 0.18:
                shifts.append(v)
        v = np.median(shifts)
        good = [a for a in shifts if abs(a - v) < 2]
        assert len(good) >= 4
        v = np.median(good)
        spec = np.array([profile(x, y, k, shift=v, blur=blur) for k in centers])
        spectra.append(spec)
        corr = [np.corrcoef(a, b)[0, 1] for a, b in zip(spec[:8], guide[:8])]
        rows.append(
            {
                "name": name,
                "role": "search" if name in SEARCH else "injection",
                "matched": len(good),
                "lag_kms": v,
                "lag_sd": np.std(good),
                "blue_corr": np.median(corr),
            }
        )
    table = pd.DataFrame(rows)
    print(table.round(3).to_string(index=False), flush=True)
    table.to_csv("moving669_library.csv", index=False, float_format="%.9g")
    np.savez(raw / "moving669_lib.npz", spectra=np.array(spectra), guide=guide)
    return guide


def fit_one(w, y, mid, guide, noisy=False):
    # Tie each individual order to an external template, independently of
    # the orbital phase. Use a translation and small linear dispersion error.
    x = C * np.log(w / mid)
    use = abs(x) < 1570
    valid = (y > 0) & np.isfinite(y) & use
    if sum(valid) < (0.65 if noisy else 0.92) * sum(use):
        return
    z = np.interp(FULL, x[valid], y[valid])
    if min(x[valid]) > FULL[0] or max(x[valid]) < FULL[-1]:
        return
    a = shape(z)
    v, cc = peak(a, guide, 60)
    if cc < (0.18 if noisy else 0.55) or not np.isfinite(v):
        return
    spline = CubicSpline(FULL, guide)
    u = CORE / 1200
    lag = np.full(len(u), v)
    data = a[PAD:-PAD]
    good = np.ones(len(u), bool)
    for _ in range(5):
        x0 = CORE - lag
        g = spline(x0)
        dg = spline(x0, 1)
        design = np.column_stack([g, u * g, dg, u * dg, np.ones(len(u)), u])
        coef = np.linalg.lstsq(design[good], data[good], rcond=None)[0]
        if coef[0] < (0.25 if noisy else 0.45):
            return
        delta = (coef[2] + u * coef[3]) / coef[0]
        lag -= np.clip(delta, -2, 2)
        r = data - design @ coef
        sd = 1.4826 * np.median(abs(r[good] - np.median(r[good])))
        good &= abs(r) < 5 * sd
    if (
        good.mean() < 0.91
        or np.max(abs(lag)) > 45
        or np.ptp(lag) > 10
        or sd > (0.45 if noisy else 0.09)
    ):
        return
    final = CubicSpline(FULL, a)(CORE + lag)
    return final, [cc, v, lag.mean(), np.ptp(lag), sd]


def design(guide):
    u = CORE / 1200
    g = guide[PAD:-PAD]
    first = np.gradient(g, DX)
    second = np.gradient(first, DX)
    x = np.column_stack(
        [np.ones(len(u)), u, u * u, g, g * u, g * u * u, first, u * first, second]
    )
    return np.linalg.qr(x)[0]


def project(y, q):
    return y - (y @ q) @ q.T


def keck(guide):
    visits = inventory().query("deckname=='C2'").reset_index(drop=True)
    check(visits)
    assert visits.night.nunique() == len(visits) == 60
    records = []
    for i, row in enumerate(visits.itertuples()):
        for w, y in orders(row, 1):
            mid = min(BANDS, key=lambda k: abs(w[len(w) // 2] - k))
            if abs(w[len(w) // 2] - mid) > 4:
                continue
            item = fit_one(air(w), y, mid, guide[BANDS.index(mid)])
            if item is not None:
                records.append((i, mid, *item))
    return visits, records


def compress(visits, records, guide, tag):
    rows = []
    groups = []
    for j, mid in enumerate(BANDS):
        keep = [r for r in records if r[1] == mid]
        if len(keep) < 4:
            continue
        idx = np.array([r[0] for r in keep])
        a = np.array([r[2] for r in keep])
        diag = np.array([r[3] for r in keep])
        assert len(set(idx)) == len(keep)
        # A common external basis removes changes in the primary. The
        # projected template for each night excludes all its own pixels.
        q = design(guide[j])
        proj = project(a, q)
        center = np.median(proj, axis=0)
        r = proj - center
        sigma = 1.4826 * np.median(abs(r), axis=1)
        mask = abs(r) < 5 * sigma[:, None]
        a = project(np.where(mask, proj, center), q)
        n = len(a)
        res = a - (a.sum(axis=0) - a) / (n - 1)
        assert np.max(abs(res.mean(axis=0))) < 1.0e-8
        sd = 1.4826 * np.median(abs(res), axis=1)
        rows.append(
            {
                "center": mid,
                "nights": n,
                "cc": np.median(diag[:, 0]),
                "lag": np.median(diag[:, 2]),
                "max_stretch": max(diag[:, 3]),
                "scatter": np.median(sd),
                "masked": 1 - mask.mean(),
            }
        )
        groups.append((j, idx, res, sd, q, mask))
    table = pd.DataFrame(rows)
    print(table.round(4).to_string(index=False), flush=True)
    table.to_csv("moving669_" + tag + ".csv", index=False, float_format="%.8g")
    return groups


if __name__ == "__main__":
    guide = library()
    d, rec = keck(guide)
    groups = compress(d, rec, guide, "orders")
    print("Distinct nights", len(set(np.concatenate([g[1] for g in groups]))))
