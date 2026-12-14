"""Forecast fixed spectral blends at independent epochs and in the HIRES red orders."""

import numpy as np
import pandas as pd
from astropy.io import fits
from extra669_inputs import fetch, manifest
from extra669_spectra import observation
from moving669_orders import (
    CORE,
    DX,
    FULL,
    C,
    air,
    design,
    fit_one,
    inventory,
    orders,
    profile,
    project,
    raw,
    reference,
)
from moving669_recovery import ratio
from moving669_scan import tracks
from scipy.ndimage import convolve1d

# The first row is the strongest (non-significant) blue search peak.
# The other two are the least-disfavored eclipse simulations.
TESTS = [
    ("hd85512_harps", 4700, 65.0, 47.5, np.nan),
    ("gj581_harps", 3500, 5.0, 0.0, 3993.0),
    ("gj581_harps", 3500, 5.0, 2.5, 4494.0),
]
OFF = np.r_[0, np.arange(-35, -14, 1.25), np.arange(15, 36, 1.25)]


def observations():
    sites = {}
    for row in manifest():
        name = row["file"]
        if not name.startswith(("ex104", "ex16976", "nres")):
            continue
        fetch(row)
        meta, x, y = observation(name)
        if meta["site"] not in ["ctio", "flwo", "cpt"]:
            continue
        w = np.exp(x / (C * 1000))
        sites.setdefault(meta["site"], []).append(
            (meta["date"], meta["btjd"], dict(enumerate(zip(w, y))))
        )
    sites["hires"] = []
    for row in inventory().query("deckname=='C2'").itertuples():
        red = {
            i: (air(w), y)
            for i, (w, y) in enumerate(orders(row, 3))
            if abs(w[len(w) // 2] - 6730) < 6 and np.mean(y > 0) > 0.90
        }
        if red:
            sites["hires"].append((row.night, row.t, red))
    return sites


def prepare(site, visits):
    ref = reference()
    lib = {}
    tab = pd.read_csv("moving669_library.csv").set_index("name")
    for name in {r[0] for r in TESTS}:
        d = fits.getdata(raw / (name + ".fits"), 1)[0]
        lib[name] = (
            C * np.log(d["WAVE"].astype(float)),
            d["FLUX"].astype(float),
            tab.loc[name, "lag_kms"],
        )
    out = []
    for order, (w, _) in visits[0][2].items():
        mid = round(np.median(w))
        if site != "hires" and (not 4700 <= mid <= 6200 or 5260 < mid < 5385):
            continue
        if site == "hires":
            mid = 6729
        guide = profile(*ref, mid, blur=0.9)
        q = design(guide)
        values = []
        times = []
        for date, t, obs in visits:
            if order not in obs:
                continue
            a = fit_one(*obs[order], mid, guide, noisy=site in ["cpt", "ctio"])
            if a is None:
                continue
            values.append(a[0])
            times.append((date, t))
        if not values:
            continue
        index = pd.DataFrame(times, columns=["day", "time"])
        averaging = pd.get_dummies(index.day, dtype=float).to_numpy().T
        if len(averaging) != index.day.nunique():
            raise ValueError("dates")
        if site != "flwo" and len(averaging) < 2:
            continue
        averaging /= averaging.sum(axis=1)[:, None]
        residual = project(np.stack(values), q)
        sigma = 1.4826 * np.median(abs(residual), axis=1)
        mask = abs(residual) < 5 * sigma[:, None]
        y = averaging @ project(mask * residual, q)
        if len(y) > 1:
            y -= np.mean(y, axis=0)
        noise = 1.4826 * np.median(abs(y))
        # Use a constant order weight in all shifts. The per-pixel
        # standard error is only a floor, especially for single spectra.
        st = {
            name: profile(x, f, mid, shift=lag, blur=2.1)
            for name, (x, f, lag) in lib.items()
        }
        out.append((mid, index, averaging, q, mask, y, noise, st))
    return out


def broaden(y, rotation):
    if rotation == 0:
        return y
    # Uniform disk projected rotation kernel, minus edge bins of zero weight.
    radius = max(8, int(np.ceil(rotation / DX)))
    speeds = np.arange(-radius, radius + 1) * DX
    kern = np.sqrt(np.maximum(1 - (speeds / rotation) ** 2, 0))
    return convolve1d(y, kern / kern.sum())


def measure(sample, model, rotation):
    name, temp, k, gamma, prediction = model
    numer = []
    denom = []
    epochs = set()
    for mid, index, av, q, mask, y, noise, st in sample:
        spec = broaden(st[name], rotation)
        vel = tracks(index.time.to_numpy(), np.array([[1, k, gamma]]))[0]
        epochs.update(index.day)
        x = CORE - vel[:, None] - OFF[:, None, None]
        assert np.max(abs(x)) <= max(FULL)
        # Use identical masks and the same alignment nuisance projection
        # before combining spectra into one independent sample per night.
        z = project(np.interp(x, FULL, spec), q)
        z = av @ project(z * mask, q)
        if z.shape[1] > 1:
            z -= z.mean(axis=1, keepdims=True)
        z *= ratio(mid, temp)
        numer.append(np.sum(z * y, axis=(1, 2)) / noise**2)
        denom.append(np.sum(z * z, axis=(1, 2)) / noise**2)
    a = np.array(numer)
    b = np.array(denom)
    n = len(a)
    value = a.sum(axis=0) / b.sum(axis=0)
    sig = 1 / np.sqrt(sum(b[:, 0]))
    off = np.std(value[1:], ddof=1)
    jk = 0.0
    if n > 1:
        leave = (sum(a[:, 0]) - a[:, 0]) / (sum(b[:, 0]) - b[:, 0])
        jk = np.std(leave) * np.sqrt(n - 1)
    sigma = max(sig, off, jk)
    return {
        "name": name,
        "K_kms": k,
        "offset_kms": gamma,
        "rotation_kms": rotation,
        "nights": len(epochs),
        "orders": n,
        "light_ppm": value[0] * 1e6,
        "formal_ppm": 1e6 * sig,
        "offset_ppm": 1e6 * off,
        "order_jk_ppm": 1e6 * jk,
        "sigma_ppm": sigma * 1e6,
        "pred_ppm": prediction,
        "discrepancy": (prediction / 1e6 - value[0]) / sigma,
    }


def run():
    rows = []
    for site, visits in observations().items():
        sample = prepare(site, visits)
        if site == "hires" and not sample:
            print("No usable red MAKEE orders in", len(visits), "populated records")
            continue
        assert len(sample) > 0
        for model in TESTS:
            if site == "hires" and model[2] == 65.0:
                continue
            for rot in [0, 2, 5]:
                rows.append(dict(site=site, **measure(sample, model, rot)))
        print(site, len(visits), len(sample), flush=True)
    table = pd.DataFrame(rows)
    print(table[table.rotation_kms == 2].round(2).to_string(index=False))
    table.to_csv("moving669_external.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
