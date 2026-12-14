"""Compare fixed-clock photometry with field and scan controls."""

import numpy as np
import pandas as pd
from independent_flux import E, H, P
from legacy_epochs import clock, fit, shape

from gaia_field import calibrate, crossings, prepare, validation
from gaia_field_fetch import HOST, STARS


def profile(x, y, w):
    s = shape(x)
    depth, err = fit(y, w, s)
    # Transit depth injection in fractional baseline units. The target stars
    # never enter the reference ensemble and the injection misses training.
    injected = fit(y + 187 * s, w, s)[0] - depth
    controls = []
    for dt in np.arange(1, 501) * P / 501:
        if min(dt, P - dt) * 24 < 1.16 * H:
            continue
        shifted = (x - 24 * dt + 12 * P) % (24 * P) - 12 * P
        if sum(abs(shifted) < H / 2) < 2:
            continue
        a, b = fit(y, w, shape(shifted))
        if np.isfinite(a / b):
            controls.append(a / b)
    tail = (1 + sum(np.array(controls) >= depth / err)) / (1 + len(controls))
    return {
        "n": len(x),
        "depth_ppm": depth,
        "err_ppm": err,
        "step_ppm": injected,
        "controls": len(controls),
        "tail": tail,
    }


def timing(v, y, w):
    n = np.rint((v.t.to_numpy() - E) / P)
    draw = np.random.default_rng(8152).multivariate_normal([0, 0], clock(), size=4096)
    offset = (draw[:, 0, None] + draw[:, 1, None] * n[None, :]) / 60
    xx = v.dt.to_numpy() - offset
    a = np.array([fit(y, w, s) for s in shape(xx)])
    return {
        "two_hits": np.mean((abs(xx) < H / 2).sum(axis=1) >= 2),
        "depth16": np.nanpercentile(a[:, 0], 16),
        "depth84": np.nanpercentile(a[:, 0], 84),
        "error_median": np.nanmedian(a[:, 1]),
        "pos3_frac": np.mean(a[:, 0] > 3 * a[:, 1]),
    }


def scan(v, y, w):
    # Only fit on training groups. Hold out validation groups and every
    # candidate date. Use a linear gate term and both scan harmonics.
    h = v.theta.to_numpy()
    X = np.column_stack(
        [
            np.ones(len(h)),
            v.gate - 9,
            np.cos(h),
            np.sin(h),
            np.cos(2 * h),
            np.sin(2 * h),
        ]
    )
    tr = (v.split.to_numpy() == "train") & np.isfinite(h)
    assert np.linalg.matrix_rank(X[tr]) == X.shape[1]
    sw = np.sqrt(w[tr])
    beta = np.linalg.lstsq(X[tr] * sw[:, None], y[tr] * sw, rcond=None)[0]
    return X[:, 1:] @ beta[1:]


def analyze(obs, v):
    o = prepare(obs, v)
    a = calibrate(o)
    val = validation(o, a)
    fits = []
    events = []
    for sid, tic in STARS.items():
        target = a[a.source_id == sid].sort_values("visit")
        z = v.loc[target.visit]
        x = z.dt.to_numpy()
        y = target.depth.to_numpy()
        w = target.sig.to_numpy() ** -2
        hit = abs(x) < H / 2
        assert sum(hit) == 2
        name = target.bin.iloc[0]
        passed = val[
            (val["sample"] == name) & val["set"].isin(["held stars", str(tic)])
        ]
        chosen = (
            len(passed) == 2 and passed.improved.all() and target.field.notna().all()
        )
        field = target.field.to_numpy()
        for r in target[target.inside].itertuples():
            vr = v.loc[r.visit]
            events.append(
                {
                    "tic": tic,
                    "visit": r.visit,
                    "dt_hr": vr["dt"],
                    "host_scan_deg": np.rad2deg(vr.theta),
                    "host_gate": vr.gate,
                    "fov": r.fov,
                    "row": r.row,
                    "flag": r.flag,
                    "deficit_ppm": r.depth,
                    "field_n": r.field_n,
                    "field_ppm": r.field,
                    "field_error_ppm": r.field_error,
                    "same_row_n": r.row_corr_n,
                    "same_row_ppm": r.row_corr,
                    "same_flag_n": r.flag_corr_n,
                    "same_flag_ppm": r.flag_corr,
                }
            )
        variants = {"uncorrected": np.zeros(len(y)), "field": field}
        if sid == HOST:
            variants["scan"] = scan(z, y, w)
        for kind, c in variants.items():
            use = np.isfinite(c)
            if not use[hit].all():
                continue
            if not use.all():
                fits.append(
                    {"tic": tic, "mode": "raw for " + kind, "primary": False}
                    | profile(x[use], y[use], w[use])
                )
            res = y[use] - c[use]
            row = {
                "tic": tic,
                "mode": kind,
                "primary": kind == ("field" if chosen else "uncorrected"),
            }
            weight = w[use]
            if kind == "field":
                weight = 1 / (1 / weight + target.field_error.to_numpy()[use] ** 2)
            row.update(profile(x[use], res, weight))
            if sid == HOST:
                row.update(timing(z[use], res, weight))
                val_dates = z.split.to_numpy()[use] == "validate"
                row.update(
                    validation_mad_ppm=np.median(
                        abs(
                            res[val_dates]
                            - np.median(res[z.split.to_numpy()[use] == "train"])
                        )
                    )
                )
            fits.append(row)
    return {
        "gaia_holdout": val,
        "gaia_field_events": pd.DataFrame(events),
        "gaia_field_fits": pd.DataFrame(fits),
    }


if __name__ == "__main__":
    for name, d in analyze(*crossings()).items():
        print(name, d.round(4).to_string(index=False))
        d.to_csv(name + ".csv", index=False, float_format="%.9g")
