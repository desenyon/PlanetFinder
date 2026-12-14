"""Test HIP 8152 at frozen transit times with ASAS-SN Sky Patrol V3."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from ground import hip, phase

ROOT = "https://asassn-v3.ifa.hawaii.edu/v3/"
URL = ROOT + "r/db0f41e10a70de2f/stars/95588740/lc?format=csv"
DIGEST = "5ec4de73d7b36a4bb561d801c792946d2816a06f4a5b3443b374f38b3244da87"


def load():
    path = Path("raw/asassn_v3.csv")
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        with requests.get(URL, timeout=120, auth=lambda r: r) as r:
            r.raise_for_status()
            if sha256(r.content).hexdigest() != DIGEST:
                raise ValueError("Review updated V3 source")
            path.write_bytes(r.content)
    if sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("V3 source mismatch")
    d = pd.read_csv(path, comment="#")
    assert len(d) == 6330 and not d.duplicated(["camera", "image_num"]).any()
    return d.assign(t=d.bjd - 2457000)


def profile(d, orb, band, cut):
    p, e, h = hip[orb]
    d = d.copy()
    if band != "both":
        d = d[d.band == band]
    n = len(d)
    inside = lambda t: abs(phase(t, p, e)) < h / 2
    hits = inside(d.t).sum()
    for other, (pp, ee, hh) in hip.items():
        if other != orb:
            d = d[abs(phase(d.t, pp, ee)) > hh / 2 + 0.25]
    d = d.copy()
    d["g"] = d.band + "_" + d.camera
    d["inside"] = inside(d.t)
    # Require off-transit samples to measure each camera's baseline.
    d = d[~d.groupby("g").inside.transform("min")].reset_index(drop=True)
    t = d.t.to_numpy()
    med = d.groupby("g").flux.transform("median")
    y = ((d.flux / med - 1) * 1e6).to_numpy()
    w = ((med / d.flux_err / 1e6) ** 2).to_numpy()
    z = pd.get_dummies(d.g, dtype=float).to_numpy()
    nights, idx = np.unique(np.floor(t), return_inverse=True)

    def shape(mid):
        return np.clip(0.5 + (0.5 * h - abs(phase(t, p, mid))) / (0.16 * h), 0, 1)

    def measure(x):
        # Project off weighted group means to isolate the signed depth.
        xr = x - z @ ((z.T @ (x * w)) / (z.T @ w))
        return -w * xr / (w @ xr**2)

    x = shape(e)
    L = measure(x)
    depth = L @ y
    r = y + depth * x
    resid = r - z @ ((z.T @ (w * r)) / (z.T @ w))
    # HC1 by integer BTJD, so nearby visits do not count as independent.
    scores = np.bincount(idx, weights=L * resid)
    cluster = np.linalg.norm(scores) * np.sqrt(
        len(nights) / (len(nights) - 1) * (len(t) - 1) / (len(t) - z.shape[1] - 1)
    )
    # Each shifted clock reuses samples, so this is a scatter check only.
    controls = []
    for j in range(1, 502):
        if min(j, 502 - j) * p / 502 <= 1.2 * h / 24:
            continue
        shifted = shape(e + p * j / 502)
        if shifted.max() >= 0.5:
            controls.append(measure(shifted) @ y)
    used = d[d.inside]
    cycles = np.rint((used.t - e) / p).astype(int)
    injection = L @ (y - 187 * x) - depth
    np.testing.assert_allclose(injection, 187, atol=1e-5)
    return {
        "orbit": "d" if orb == "short" else orb,
        "band": band,
        "quality": cut,
        "accepted": n,
        "hits": hits,
        "usable": len(used),
        "events": cycles.nunique(),
        "depth_ppm": depth,
        "cluster_ppm": cluster if cycles.nunique() >= 3 else np.nan,
        "shifts": len(controls),
        "shift_sd_ppm": np.std(controls, ddof=1),
        "inj_delta_ppm": injection,
    }


def select(a, cut):
    return a[
        ((a.quality & cut) == 0)
        & (a.detected == 1)
        & (a.flux > 0)
        & (a.flux_err > 0)
        & np.isfinite(a.t + a.flux + a.flux_err)
    ]


if __name__ == "__main__":
    a = load()
    rows = [
        profile(select(a, cut), orb, band, cut)
        for cut in [1559, 8063]
        for orb in hip
        for band in ["both", "g", "V"]
    ]
    out = pd.DataFrame(rows)
    print(out.round(1).to_string(index=False))
    out.to_csv("patrol_flux.csv", float_format="%.6g", index=False)
