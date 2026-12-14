"""Gaia DR4 spectral checks. Do not combine with velocities from the same exposures."""

import numpy as np
import pandas as pd
from independent_flux import E, H, P, btjd, gaia, hip, phase
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

C = 299792458.0
WAVE = 846 + np.arange(961) * 0.025


def velocity(f, sigma, method):
    good = np.isfinite(f + sigma) & (sigma > 0)
    clean = np.where(good, f, 0)
    total = clean.sum(axis=0)
    out = []
    for i, y in enumerate(f):
        count = good.sum(axis=0) - good[i]
        use = good[i] & (count >= 10)
        temp = (total - clean[i]) / np.maximum(1, count)
        temp = np.interp(WAVE, WAVE[count >= 10], temp[count >= 10])
        interp = CubicSpline(WAVE, temp)
        true = -WAVE * interp(WAVE, 1) / C
        smooth = gaussian_filter1d(temp, 0.8)
        slope = -WAVE * np.gradient(smooth, WAVE) / C
        if method == "cubic":
            slope = true
        design = np.column_stack([np.ones(len(temp)), WAVE - 858, temp, slope])
        weight = 1 / sigma[i, use]
        operator = np.linalg.pinv(design[use] * weight[:, None])[-1]
        gain = (operator * weight) @ true[use]

        projection = operator * weight
        scale = (len(f) - 1) / len(f)
        rv = scale * (projection @ (y[use] - temp[use]))
        err = np.linalg.norm(operator) * np.sqrt(scale)
        out.append((rv, err, gain, use.sum()))
    return np.array(out).T


def inject(f, dv):
    new = f.copy()
    for i, (y, v) in enumerate(zip(f, dv)):
        ok = np.isfinite(y)
        new[i, ok] = CubicSpline(WAVE[ok], y[ok])(WAVE[ok] / (1 + v / C))
    return new


def fit_operator(x, err):
    design = np.column_stack([np.ones(len(x)), x])
    matrix = design / err[:, None]
    return np.linalg.pinv(matrix) / err[None, :]


def rvs():
    a = gaia("rvs").sort_values("transit_id")
    b = gaia("rv").sort_values("transit_id")
    assert a.transit_id.is_unique and np.array_equal(a.transit_id, b.transit_id)
    assert max(abs(a.obs_time_rv.to_numpy() - b.obs_time_rv.to_numpy()) * 86400) < 0.001
    t = btjd(a.obs_time_rv.to_numpy(), "TCB")
    f = np.stack(a.flux).astype(float)
    sig = np.stack(a.flux_error).astype(float)
    assert f.shape == (20, 961) and b.rv_validity_flag.all()
    pipeline = b.radial_velocity.to_numpy(dtype=float) * 1000
    design = np.column_stack(
        [
            -np.sin(2 * np.pi * (t - e) / p)
            for p, e, _ in (hip["b"], hip["c"], hip["short"])
        ]
    )
    rows = []
    gains = []
    for method in ["smooth", "cubic"]:
        rv, err, gain, n = velocity(f, sig, method)

        def response(dv, method=method):
            return (
                velocity(inject(f, dv), sig, method)[0]
                - velocity(inject(f, -dv), sig, method)[0]
            ) / 2

        # Numerical derivative of the complete measurement at each clock,
        # including the response to motion in the 19 comparison spectra.
        deriv = np.column_stack([response(500 * col) / 500 for col in design.T])
        rawop = fit_operator(design, err)
        op = fit_operator(deriv, err)
        for k, key in enumerate(["b", "c", "short"]):
            for amplitude in [0.8, 250.0]:
                delta = response(design[:, k] * amplitude) / amplitude
                measured = op @ delta
                gains.append(
                    {
                        "method": method,
                        "clock": key,
                        "amplitude_ms": amplitude,
                        "uncalibrated": (rawop @ delta)[1 + k],
                        "recovered": measured[1 + k],
                        "max_leakage": max(abs(np.delete(measured[1:], k))),
                    }
                )
        for label, keep in [
            ("all", np.ones(len(t), bool)),
            ("exclude_deblended", a.deblended_ccds.to_numpy() == 0),
        ]:
            project = fit_operator(deriv[keep], err[keep])
            beta = project @ rv[keep]
            residual = rv[keep] - beta[0] - deriv[keep] @ beta[1:]
            scale = max(
                1.0,
                np.sqrt(np.sum((residual / err[keep]) ** 2) / (keep.sum() - len(beta))),
            )
            rows.append(
                {
                    "method": method,
                    "sample": label,
                    "visits": keep.sum(),
                    "new_visits": 0,
                    "contaminated": a.is_contaminated[keep].sum(),
                    "nearest_hours": min(abs(phase(t[keep], P, E))),
                    "min_pixels": int(n[keep].min()),
                    "template_gain": np.median(gain[keep]),
                    "correlation": np.corrcoef(rv[keep], pipeline[keep])[0, 1],
                    "difference_scatter_ms": np.std(rv[keep] - pipeline[keep], ddof=1),
                    "median_error_ms": np.median(err[keep]),
                    "K_ms": beta[-1],
                    "scaled_formal_error_ms": scale
                    * np.linalg.norm(project[-1] * err[keep]),
                }
            )
    return pd.DataFrame(rows), pd.DataFrame(gains)


def integral(x, y):
    # Fixed pseudo-wavelength integration. No extrapolation or flux calibration to TESS.
    assert len(y) == 60 and (np.diff(x) > 0).all() and x.min() < 8 and x.max() > 50
    z = np.r_[8.0, x[(x > 8) & (x < 50)], 50.0]
    return np.trapz(np.interp(z, x, y), z)


def xp():
    a = gaia("xpe").set_index("transit_id")
    p = gaia("phot").set_index("transit_id").loc[a.index]
    q = gaia("xpq").set_index("transit_id")
    assert a.index.is_unique and len(a) == len(p) == 66
    t = btjd(p.g_obs_time.to_numpy(), "TCB")
    rows = []
    for band in ["bp", "rp"]:
        b = a.filter(regex="^" + band + "_").rename(columns=lambda x: x[3:])
        flags = b.ccd_proc_flags.to_numpy()
        # A crowding record can be triggered by either channel.
        combined = a.bp_ccd_proc_flags | a.rp_ccd_proc_flags
        assert np.all(((combined & 8192) != 0) == b.index.isin(q.index))
        vals = np.full(len(b), np.nan)
        for i, r in enumerate(b.itertuples()):
            if r.gate != 2 or (r.ccd_proc_flags & 511) != 0 or len(r.masked_samples):
                continue
            if np.isfinite(r.flux + r.flux_error + r.pseudo_wavelength).all():
                vals[i] = integral(r.pseudo_wavelength, r.flux)
        ok = np.isfinite(vals)
        tband = t.copy()
        has = np.isfinite(b.obs_time)
        tband[has] = btjd(b.obs_time[has].to_numpy(), "TCB")
        keep = ok & (abs(phase(tband, P, E)) > H / 2 + 0.25)
        for period, epoch, dur in [hip["b"], hip["c"]]:
            keep &= abs(phase(tband, period, epoch)) > dur / 2 + 0.25
        center = np.median(vals[keep])
        scatter = 1.4826 * np.median(abs(vals[keep] - center)) / center * 1e6
        for i in np.where(abs(phase(t, P, E)) <= H / 2)[0]:
            rec = q.loc[b.index[i]]
            untreated = rec[band + "_untreated_blending_sources"]
            treated = rec[band + "_treated_blending_sources"]
            rows.append(
                {
                    "band": band,
                    "epoch": round((t[i] - E) / P),
                    "flags": flags[i],
                    "usable": ok[i],
                    "untreated": len(untreated) if untreated is not None else 0,
                    "treated": len(treated) if treated is not None else 0,
                    "controls": keep.sum(),
                    "scatter_ppm": scatter,
                    "deficit_ppm": (1 - vals[i] / center) * 1e6,
                }
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    fits, gains = rvs()
    for name, df in [("rvs", fits), ("injection", gains), ("xp", xp())]:
        print(df.round(5).to_string(index=False))
        df.to_csv("centroid_" + name + ".csv", index=False, float_format="%.9g")
