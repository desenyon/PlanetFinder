"""Unvalidated cycle 8 draft. RVS gain is biased. See GOALS.md before use.

Gaia RVS differential velocities, XP pseudo-band and crowding diagnostics."""

import numpy as np
import pandas as pd
from independent_flux import E, H, P, btjd, gaia, hip, phase
from rv import fit
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

C = 299792458.0


def velocity(a):
    # A common wavelength grid in the barycentric frame at 0.025 nm intervals.
    f = np.stack(a.flux).astype(float)
    sigma = np.stack(a.flux_error).astype(float)
    assert f.shape == (20, 961)
    wave = 846 + np.arange(f.shape[1]) * 0.025
    good = np.isfinite(f + sigma) & (sigma > 0)
    clean = np.where(good, f, 0)
    total = clean.sum(axis=0)
    out = []
    for i, y in enumerate(f):
        count = good.sum(axis=0) - good[i]
        use = good[i] & (count >= 10)
        temp = (total - clean[i]) / np.maximum(1, count)
        temp = np.interp(wave, wave[count >= 10], temp[count >= 10])
        smooth = gaussian_filter1d(temp, 0.8)
        slope = -wave * np.gradient(smooth, wave) / C
        design = np.column_stack([np.ones(len(temp)), wave - 858, temp, slope])
        weight = 1 / sigma[i, use]
        operator = np.linalg.pinv(design[use] * weight[:, None])[-1]
        projection = operator * weight
        # Each equal-weight leave-one-out template is referenced to the other
        # 19 visits. Convert to shifts relative to the full sample's mean.
        scale = (len(f) - 1) / len(f)
        rv = scale * (projection @ (y[use] - temp[use]))
        err = np.linalg.norm(operator) * np.sqrt(scale)
        interp = CubicSpline(wave, temp)
        gain = (
            projection
            @ (interp(wave[use] * (1 - 500 / C)) - interp(wave[use] * (1 + 500 / C)))
            / 1000
        )
        out.append((rv, err, gain, use.sum()))
    return np.array(out).T


def rvs():
    a = gaia("rvs").sort_values("transit_id").reset_index(drop=True)
    b = gaia("rv").sort_values("transit_id").reset_index(drop=True)
    assert a.transit_id.is_unique and a.transit_id.equals(b.transit_id)
    assert (abs(a.obs_time_rv - b.obs_time_rv) * 86400).max() < 0.001
    rv, err, gain, n = velocity(a)
    pipeline = (b.radial_velocity.to_numpy(dtype=float) - 41.5) * 1e3
    t = btjd(a.obs_time_rv.to_numpy(), "TCB")
    d = pd.DataFrame({"BJD": t + 2457000, "RVel": rv, "e_RVel": err, "Inst": "Gaia"})
    rows = []
    for name, keep in [
        ("all", np.ones(len(d), bool)),
        ("no_deblending", a.deblended_ccds == 0),
    ]:
        beta, se, *_ = fit(d[keep], output=False)
        df = rv[keep] - pipeline[keep]
        rows.append(
            {
                "sample": name,
                "visits": keep.sum(),
                "new_visits": 0,
                "contaminated": a.is_contaminated[keep].sum(),
                "nearest_hours": min(abs(phase(t[keep], P, E))),
                "min_pixels": n[keep].min(),
                "median_gain": np.median(gain[keep]),
                "min_gain": min(gain[keep]),
                "max_gain": max(gain[keep]),
                "correlation": np.corrcoef(rv[keep], pipeline[keep])[0, 1],
                "difference_scatter_ms": np.std(df, ddof=1),
                "median_error_ms": np.median(err[keep]),
                "K_ms": beta[-1],
                "error_ms": se[-1],
            }
        )
    return pd.DataFrame(rows)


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
    print("Unvalidated draft. RVS injection gain requires recalibration.")
    for name, func in [("rvs", rvs), ("xp", xp)]:
        df = func()
        print(df.round(5).to_string(index=False))
        df.to_csv("draft_centroid_" + name + ".csv", index=False, float_format="%.9g")
