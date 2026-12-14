"""Forecast and test a two-planet timing pattern on actual TESS and CHEOPS cadences."""

from pathlib import Path

import batman
import numpy as np
import pandas as pd
from astropy.io import fits
from followup_preflight import inputs
from ground import hip, phase
from timing_orbits import predictions

# Radius ratio, impact parameter and duration, Hobson et al. (2026).
SHAPE = {"b": (0.02460, 0.583, 3.44), "c": (0.02374591, 0.354, 4.79)}


def curve(t, planet, exp, mode):
    r, b, h = SHAPE[planet]
    p = batman.TransitParams()
    p.per = hip[planet][0]
    p.t0 = 0.0
    if mode == "shorter":
        h = hip[planet][2]
    p.rp = r
    p.a = np.sqrt(b * b + ((1 + r) ** 2 - b * b) / np.sin(np.pi * h / 24 / p.per) ** 2)
    p.inc = np.degrees(np.arccos(b / p.a))
    p.ecc, p.w = 0.0, 90.0
    p.limb_dark = "quadratic"
    p.u = [0.35, 0.2] if mode != "limb" else [0.5, 0.15]

    def model(dt):
        m = batman.TransitModel(
            p,
            np.ascontiguousarray(t - dt / 86400),
            supersample_factor=7,
            exp_time=exp / 86400,
        )
        return m.light_curve(p) - 1

    return model


def visits(mode):
    for item in inputs():
        file = Path("raw") / item["file"]
        d = fits.getdata(file, 1)
        ch = file.name.startswith("CH")
        if ch:
            t = d["BJD_TIME"] - 2457000
            flux = d["FLUX"]
            err = d["FLUXERR"]
            ok = (d["STATUS"] == 0) & (d["EVENT"] == 0)
            roll = np.radians(d["ROLL_ANGLE"])
        else:
            t = d["TIME"]
            col = "SAP_FLUX" if mode == "sap" else "PDCSAP_FLUX"
            flux = d[col].astype(float)
            err = d[col + "_ERR"].astype(float)
            ok = d["QUALITY"] == 0
            roll = None
        ok &= np.isfinite(t + flux + err) & (flux > 0) & (err > 0)
        for k in SHAPE:
            p, e = hip[k][:2]
            duration = SHAPE[k][2]
            use = ok.copy()
            for other, (p2, e2, h2) in hip.items():
                if other != k:
                    width = SHAPE[other][2] if other in SHAPE else h2
                    use &= abs(phase(t, p2, e2)) > width / 2 + 0.35
            for epoch in np.unique(np.rint((t[use] - e) / p)).astype(int):
                x = t - e - p * epoch
                mask = use & (abs(x * 24) < 1.25 * duration)
                tm = x[mask]
                if len(tm) < 50:
                    continue
                u = tm * 24 / duration
                if min(sum(u < -0.55), sum(u > 0.55)) < 12:
                    continue
                if min(sum(abs(u - j) < 0.08) for j in [-0.47, 0.47]) < 3:
                    continue
                scale = np.median(flux[mask][abs(u) > 0.55])
                cols = [np.ones(len(u)), u]
                if mode == "quadratic":
                    cols.append(u * u)
                if ch:
                    ang = roll[mask]
                    cols.extend(
                        [np.sin(ang), np.cos(ang), np.sin(2 * ang), np.cos(2 * ang)]
                    )
                yield (
                    k,
                    epoch,
                    "CHEOPS" if ch else "TESS",
                    file.stem,
                    tm,
                    60 if ch else 120,
                    flux[mask] / scale - 1,
                    err[mask] / scale,
                    np.column_stack(cols),
                )


def event(v, orbits, mode):
    k, n, instrument, file, t, exp, y, err, baseline = v
    row = orbits[k].loc[n]
    f = curve(t, k, exp, mode)
    ref = f(row.base_s)
    deriv = (f(row.base_s + 1) - f(row.base_s - 1)) / 2
    # Evaluate the full light-curve changes before the linear timing fit.
    delta = f(row.base_s + row.nominal_s) - ref
    large = f(row.base_s + row.upper_s) - ref
    design = np.column_stack([baseline, ref, deriv])
    matrix = np.linalg.pinv(design / err[:, None]) / err[None, :]
    coord = matrix[-1]
    betas = matrix @ np.column_stack([y - ref, y - ref + delta, y - ref + large])
    measured, injected, upper = betas[-1]
    # Optimistic floor assumes known shape and baseline with independent errors.
    ideal = 1 / np.linalg.norm(deriv / err)
    white = np.linalg.norm(coord * err)
    residual = y - ref - design @ betas[:, 0]
    # Sum the per-cadence influences in 20-minute blocks with staggered starts.
    binned = []
    for start in np.arange(4) / 4:
        group = np.floor((t - t[0]) * 72 + start).astype(int)
        binned.append(np.sum(np.bincount(group, weights=coord * residual) ** 2))
    robust = max(white, np.sqrt(np.mean(binned) * len(t) / (len(t) - len(design.T))))
    return {
        "planet": k,
        "epoch": n,
        "source": instrument,
        "visit": file,
        "samples": len(t),
        "base_s": row.base_s,
        "nominal_s": row.nominal_s,
        "upper_s": row.upper_s,
        "ideal_s": ideal,
        "white_s": white,
        "noise_s": robust,
        "linear_residual_s": measured,
        "injected_change_s": injected - measured,
        "upper_change_s": upper - measured,
        "depth_scale": 1 + betas[-2, 0],
    }


def score(q, error, signal):
    # Weighted projection removes an independent offset and slope for b and c.
    design = np.column_stack(
        [
            f
            for k in q.planet.unique()
            for f in [(q.planet == k).astype(float), (q.planet == k) * q.epoch]
        ]
    )
    e = q[error].to_numpy()

    def project(a):
        return a - design @ np.linalg.lstsq(design / e[:, None], a / e, rcond=None)[0]

    z = project(q[signal].to_numpy()) / e
    expected = np.linalg.norm(z)
    coeff = z / e / expected**2
    obs = coeff @ q.linear_residual_s
    change = (
        coeff @ q["injected_change_s" if signal == "nominal_s" else "upper_change_s"]
    )
    # Null sign test of event contributions after fitting the nuisance ephemerides.
    contrib = coeff * project(q.linear_residual_s.to_numpy())
    assert abs(contrib.sum() - obs) < 1e-6
    null = (
        np.random.default_rng(205839).choice([-1.0, 1.0], size=(20000, len(q)))
        @ contrib
    )
    return {
        "events": len(q),
        "noise": error,
        "motion": signal,
        "expected_snr": expected,
        "scale_error": 1 / expected,
        "observed_scale": obs,
        "added_scale": change,
        "tail": (1 + sum(null >= obs)) / (1 + len(null)),
    }


def run():
    orbits = predictions()
    rows = []
    for mode in ["primary", "limb", "quadratic", "shorter", "sap"]:
        events = pd.DataFrame([event(v, orbits, mode) for v in visits(mode)])
        if mode == "primary":
            print(events.groupby(["planet", "source"]).noise_s.agg(["size", "median"]))
            events.to_csv("timing_events.csv", index=False, float_format="%.10g")
        for name, q in [
            ("both", events),
            ("b", events[events.planet == "b"]),
            ("c", events[events.planet == "c"]),
            ("TESS", events[events.source == "TESS"]),
        ]:
            if mode != "primary" and name != "both":
                continue
            for noise in (
                ["ideal_s", "white_s", "noise_s"] if mode == "primary" else ["noise_s"]
            ):
                for s in ["nominal_s", "upper_s"]:
                    rows.append(dict(mode=mode, subset=name, **score(q, noise, s)))
    tab = pd.DataFrame(rows)
    tab.to_csv("timing_power.csv", index=False, float_format="%.10g")
    print(
        tab[(tab.subset == "both") & (tab.motion == "nominal_s")]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
