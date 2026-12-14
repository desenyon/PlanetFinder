"""First-order optical velocity bias from an unresolved single moving spectrum."""

import numpy as np
import pandas as pd
from moving669_orders import (
    BANDS,
    CORE,
    DOPPLER,
    FULL,
    INJECT,
    PAD,
    SEARCH,
    VEL,
    project,
    raw,
)
from moving669_recovery import TEMP, ratio
from moving669_scan import bank, grid, tracks
from scipy.interpolate import CubicSpline
from toi669_rv import curves, data


def kernels(guide):
    # A small redshift evaluates the primary at lower log wavelength.
    # Project off continuum offset, slope and primary line strength.
    out = []
    gains = []
    for j in range(len(BANDS), len(guide)):
        ref = guide[j]
        primary = ref[PAD:-PAD]
        spline = CubicSpline(FULL, ref)
        basis = np.column_stack([np.ones(len(CORE)), CORE / 1200, primary])
        q = np.linalg.qr(basis)[0]
        deriv = project(-spline(CORE, 1), q)
        out.append(deriv)
        amplitude = (
            (spline(CORE - 0.01) - spline(CORE + 0.01)) @ deriv / (deriv @ deriv) / 0.02
        )
        gains.append(amplitude)
    assert np.max(abs(np.array(gains) - 1.0)) < 0.001
    return np.stack(out)


def response(deriv, template, temp):
    curves = []
    for j, d in enumerate(deriv):
        curves.append((bank(template[len(BANDS) + j]) @ d) * ratio(DOPPLER[j], temp))
    return np.sum(curves, axis=0) / np.sum(deriv**2) * 1000


def fit(curve, models):
    d = data()
    x, z, _ = curves(d)
    y = d.RVel.to_numpy()
    error = np.hypot(d.e_RVel.to_numpy(), 2)
    q = np.linalg.qr(x / error[:, None])[0]
    y = project(y / error, q)
    z = project(z / error, q)
    K = y @ z / (z @ z)
    chi = (y - K * z) @ (y - K * z)
    v = tracks(d.t.to_numpy(), models)
    # Ratio here is the contribution to total light near 800 nm.
    bias = np.interp(v, VEL, curve)
    pattern = project(bias / error, q)
    unconstrained = (pattern @ y) / np.sum(pattern**2, axis=1)
    curvature = np.sum(pattern**2, axis=1)
    floor = np.sum((y - pattern * unconstrained[:, None]) ** 2, axis=1) - chi
    radius = np.sqrt(np.maximum(0.0, 9 - floor) / curvature)
    f = np.clip(unconstrained, 0.000484, 0.03)
    predicted = f * (pattern @ z) / (z @ z)
    loss = np.sum((y - pattern * f[:, None]) ** 2, axis=1)
    residual = np.linalg.norm(pattern * f[:, None] - predicted[:, None] * z, axis=1)
    return pd.DataFrame(
        {
            "fraction": f,
            "unconstrained": unconstrained,
            "curvature": curvature,
            "floor": floor,
            "low": np.maximum(0.000484, unconstrained - radius),
            "high": np.minimum(0.03, unconstrained + radius),
            "bias_ms": predicted,
            "delta_chi2": loss - chi,
            "departure": residual,
            "reference_ms": K,
            "ref_error_ms": 1 / np.linalg.norm(z),
        }
    )


def evaluate():
    models = grid()
    with np.load(raw / "moving669_lib.npz") as z:
        guide = z["guide"]
        spectra = z["spectra"]
    deriv = kernels(guide)
    out = []
    for k, name in enumerate(INJECT):
        vel = response(deriv, spectra[k + len(SEARCH)], TEMP[k])
        tab = fit(vel, models)
        tab["template"] = name
        tab[["multiplier", "K_kms", "offset_kms"]] = models
        tab["index"] = np.arange(len(tab))
        tab["peak_per_percent_ms"] = max(abs(vel)) * 0.01
        tab["infrared_ratio"] = ratio(22000, TEMP[k])
        out.append(tab)
    return pd.concat(out, ignore_index=True)


def summarize(table):
    rows = []
    for (name, p), a in table.groupby(["template", "multiplier"], sort=False):
        best = a.loc[a.delta_chi2.idxmin()]
        rows.append(
            {
                "template": name,
                "multiplier": int(p),
                "tested": len(a),
                "peak_per_percent_ms": best.peak_per_percent_ms,
                "reference_ms": best.reference_ms,
                "ref_error_ms": best.ref_error_ms,
                "best_K": best.K_kms,
                "best_offset": best.offset_kms,
                "best_ppm": best.fraction * 1e6,
                "best_bias_ms": best.bias_ms,
                "min_delta_chi2": best.delta_chi2,
                "within_nine": sum(a.delta_chi2 <= 9),
                "within_four": sum(a.delta_chi2 <= 4),
            }
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    result = evaluate()
    tab = summarize(result)
    print(tab.round(3).to_string(index=False))
    tab.to_csv("moving669_bias.csv", index=False, float_format="%.9g")
    result.to_csv(raw / "moving669_grid.csv", index=False)
