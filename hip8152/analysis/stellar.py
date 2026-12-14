"""Line-strength and observing-window checks at the fixed HIP 8152 periods."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from join import esps, orbits, table

from patrol_flux import load, select


def line_indices():
    # Stellar rest-frame AIR wavelengths. Keep line windows fixed for all dates.
    bands = {
        "ha": (6562.808, 1.6),
        "narrow": (6562.808, 0.6),
        "left": (6550.87, 10.75),
        "right": (6580.31, 8.75),
        "d1": (5895.924, 0.5),
        "d2": (5889.95, 0.5),
        "na_left": (5872.5, 5),
        "na_right": (5907.5, 5),
    }
    rows = []
    for p in sorted(Path("raw").glob("*.s1d.fits")):
        with fits.open(p) as h:
            assert h[0].header["SPECSYS"] == "BARYCENT"
            d = h[1].data[0]
            # Use identical pixels at each epoch after removing flagged samples.
            if not rows:
                air = d["WAVE_AIR"].copy()
                ix = {
                    k: np.where(abs(air / (1 + 41.45 / 299792.458) - c) < b / 2)[0]
                    for k, (c, b) in bands.items()
                }
            np.testing.assert_array_equal(d["WAVE_AIR"], air)
            flux = d["FLUX_CAL"]
            row = {"BJD": h[0].header["ESO QC BJD"], "BERV": h[0].header["ESO QC BERV"]}
            for k, i in ix.items():
                row[k] = np.where(d["QUAL_CAL"][i] == 0, flux[i], np.nan)
            rows.append(row)
    assert len(rows) == 26
    df = pd.DataFrame(rows).sort_values("BJD").reset_index(drop=True)
    for k in bands:
        pix = np.stack(df[k])
        use = np.isfinite(pix).all(axis=0)
        print(k, "common pixels", use.sum(), "of", len(use))
        if use.mean() < 0.8:
            raise ValueError(k)
        df[k] = pix[:, use].mean(axis=1)
    for k in ("ha", "narrow"):
        df[k] /= (df.left + df.right) / 2
    df["sodium"] = (df.d1 + df.d2) / (df.na_left + df.na_right)
    return df[["BJD", "BERV", "ha", "narrow", "sodium"]]


def clocks(t):
    for name, (p, e) in zip("bcd", orbits):
        for h in (1, 2):
            arg = 2 * np.pi * h * (t - e) / p
            yield (
                name + ("_half" if h == 2 else ""),
                np.column_stack([-np.sin(arg), np.cos(arg)]),
            )


def project(Z, X):
    return X - Z @ np.linalg.lstsq(Z, X, rcond=None)[0]


def tests(name, t, y, Z, berv=False):
    # Equal weights for activity indices. Test two quadratures with arbitrary
    # phase, conditional on the baseline, by flipping whole nights under H0.
    res = project(Z, y)
    nights, idx = np.unique(np.floor(t), return_inverse=True)
    groups = np.eye(len(nights))[idx].T
    scores = []
    rows = []
    target = dict(clocks(t))["d"][:, 0]
    target = project(Z, target)
    for label, X in clocks(t):
        A = project(Z, X)
        Q = np.linalg.qr(A)[0]
        power = np.sum((res @ Q) ** 2)
        scores.append(groups @ (Q * res[:, None]))
        rows.append(
            {
                "indicator": name,
                "berv": berv,
                "n": len(t),
                "nights": len(nights),
                "clock": label,
                "rms": np.std(res),
                "fraction": power / (res @ res),
                "signed_r": (res @ A[:, 0])
                / np.linalg.norm(A[:, 0])
                / np.linalg.norm(res),
                "window_r": np.linalg.norm(target @ Q) / np.linalg.norm(target),
            }
        )
    scores = np.column_stack(scores)
    observed = np.sum(scores.sum(axis=0).reshape(-1, 2) ** 2, axis=1)
    count = np.zeros(len(rows))
    family = np.zeros(len(rows))
    rng = np.random.default_rng(8152)
    for _ in range(50):
        sim = (rng.choice([-1.0, 1.0], (1000, len(nights))) @ scores).reshape(
            1000, -1, 2
        )
        val = np.sum(sim**2, axis=2)
        count += (val >= observed).sum(axis=0)
        family += (val.max(axis=1)[:, None] >= observed).sum(axis=0)
    for j, row in enumerate(rows):
        row.update(tail=(count[j] + 1) / 50001, six_clock_tail=(family[j] + 1) / 50001)
    return rows


def diagnostics(hi, esp):
    h = hi.dropna(subset=["SHK"])
    rows = tests(
        "SHK", h.BJD.to_numpy() - 2457000, h.SHK.to_numpy(), np.ones((len(h), 1))
    )
    for cov in (False, True):
        Z = np.ones((len(esp), 1))
        if cov:
            Z = np.column_stack([Z, esp.BERV])
        for name in ["ha", "narrow", "sodium", "fwhm", "bis"]:
            rows += tests(
                name, esp.BJD.to_numpy() - 2457000, esp[name].to_numpy(), Z, cov
            )
    # Check for larger brightness modulations out of all three transit windows.
    from ground import hip, phase

    a = select(load(), 1559)
    for p, e, hours in hip.values():
        a = a[abs(phase(a.t, p, e)) > hours / 2 + 0.25]
    for band, d in a.groupby("band"):
        group = d.band + "_" + d.camera
        y = d.flux / d.groupby(group).flux.transform("median") - 1
        rows += tests(
            "ASAS-SN " + band,
            d.t.to_numpy(),
            y.to_numpy(),
            pd.get_dummies(group, dtype=float).to_numpy(),
        )
    return pd.DataFrame(rows)


def samples():
    hi = table().reset_index(drop=True)
    esp = esps().reset_index(drop=True)
    idx = line_indices()
    np.testing.assert_allclose(idx.BJD, esp.BJD, atol=1e-7, rtol=0)
    esp = pd.concat([esp, idx.drop(columns="BJD")], axis=1)
    template = (
        pd.read_csv("raw/template_rv.csv")
        .query("band=='primary'")
        .reset_index(drop=True)
    )
    np.testing.assert_allclose(template.BJD, esp.BJD, atol=1e-7, rtol=0)
    assert len(hi) == 94 and hi.SHK.notna().sum() == 93 and len(esp) == 26
    return hi, esp, template


if __name__ == "__main__":
    hi, esp, template = samples()
    d = diagnostics(hi, esp)
    print(d.query("clock=='d'").round(4).to_string(index=False))
    print(d.nsmallest(5, "tail").round(4).to_string(index=False))
    d.to_csv("stellar_clocks.csv", index=False, float_format="%.7g")
