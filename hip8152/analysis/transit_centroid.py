"""Held-out Gaia along-scan positions at the fixed TESS clock. Units are mas."""

import numpy as np
import pandas as pd
from gaia_windows import read
from independent_flux import E, H, P, btjd, gaia, hip, phase


def visits(strict=True):
    a = read("ast")
    rows = []
    for i, r in enumerate(a.itertuples()):
        if not np.isfinite(r.obs_time_bary_corr):
            continue
        idx = np.arange(10)
        ok = (idx >= 1) & r.used_by_agis_al
        if strict:
            ok &= (idx >= 2) & (r.gates <= 15) & (r.ccd_proc_flags == 0)
        if ok.sum() < 4:
            continue
        days = (r.obs_time_tcb[ok].astype(float) + r.obs_time_bary_corr) / 8.64e13
        times = btjd(days, "TCB")
        theta = np.deg2rad(r.scan_pos_angle[ok])
        w = r.centroid_pos_al[ok]
        error = np.hypot(
            r.centroid_pos_error_al[ok].astype(float), r.agis_source_excess_noise
        )
        assert np.all(np.isfinite(w + times + theta + error)) and min(error) > 0
        years = days / 365.25 - 7.5
        u, v = np.sin(theta), np.cos(theta)
        design = np.column_stack(
            [u, v, years * u, years * v, np.full(len(w), r.parallax_factor_al)]
        )
        weight = error**-2
        t = np.average(times, weights=weight)
        rows.append(
            {
                "visit": i,
                "id": r.transit_id,
                "t": t,
                "n": len(w),
                "err": weight.sum() ** -0.5,
                "y": np.average(w, weights=weight),
                "design": np.average(design, axis=0, weights=weight),
                "ccd": idx[ok],
                "weights": weight / weight.sum(),
                "angle": np.rad2deg(theta.mean()),
            }
        )
    d = pd.DataFrame(rows).sort_values("t")
    d["group"] = np.cumsum(np.diff(d.t, prepend=d.t.iloc[0]) > 1)
    d["dt"] = phase(d.t, P, E)
    d["hit"] = abs(d.dt) <= H / 2
    for p, e, h in [hip["b"], hip["c"]]:
        d = d[abs(phase(d.t, p, e)) > h / 2 + 0.25]
    d = d.reset_index(drop=True)
    assert d.hit.sum() == 2 and d[d.hit].group.nunique() == 2
    p = gaia("phot").set_index("transit_id")
    phot = btjd(p.loc[d[d.hit].id, "g_obs_time"].to_numpy(), "TCB")
    assert max(abs(phot - d[d.hit].t) * 86400) < 20
    return d


def fit(d):
    x = np.stack(d.design)
    y = d.y.to_numpy()
    group = d.group.to_numpy()
    test = np.isin(group, group[d.hit])

    def prediction(train):
        w = 1 / d.err.to_numpy()[train]
        coeff, _, rank, _ = np.linalg.lstsq(
            x[train] * w[:, None], y[train] * w, rcond=None
        )
        assert rank == 5
        return x @ coeff

    res = y - prediction(~test)
    for k in np.unique(group[~test]):
        take = group == k
        res[take] = y[take] - prediction(~(test | take))[take]
    out = d.assign(res=res, test=test)
    return out


def pairs(d):
    # No pair contains two visits of the same group. Both temporal orders
    # enter simulations so neither control is tied to a specific scan angle.
    c = d[~d.test]
    g = c.group.to_numpy()
    i, j = np.where(g[:, None] != g[None, :])
    return np.stack([c.res.to_numpy()[i], c.res.to_numpy()[j]], axis=1)


def analyze(strict):
    d = fit(visits(strict))
    controls = d[~d.test]
    ref = pairs(d)
    amp = np.linalg.norm(ref, axis=1)
    hits = d[d.hit]
    actual = np.linalg.norm(hits.res)
    al = np.stack(hits.design)[:, :2]
    angle = np.degrees(np.arccos(np.clip(abs(al[0] @ al[1]), 0, 1)))
    mode = "clean" if strict else "accepted"
    stats = {
        "mode": mode,
        "visits": len(d),
        "controls": len(controls),
        "control_groups": controls.group.nunique(),
        "control_rms_uas": np.sqrt(np.mean(controls.res**2)) * 1e3,
        "pairs": len(ref) // 2,
        "angle_deg": angle,
        "condition": np.linalg.cond(al),
        "pair_uas": actual * 1e3,
        "cutoff_uas": np.quantile(amp, 0.99, method="higher") * 1e3,
        "tail": (1 + (amp >= actual).sum() / 2) / (1 + len(ref) / 2),
    }
    results = []
    for r in hits.itertuples():
        match = d[(~d.hit) & (abs(d.t - r.t) * 24 <= 4)]
        other = match.loc[(match.t - r.t).abs().idxmin()] if len(match) else None
        results.append(
            {
                "mode": mode,
                "epoch": round((r.t - E) / P),
                "minutes": r.dt * 60,
                "angle_deg": r.angle,
                "nccd": r.n,
                "formal_uas": r.err * 1e3,
                "res_uas": r.res * 1e3,
                "tail": (1 + (controls.res.abs() >= abs(r.res)).sum())
                / (1 + len(controls)),
                "nearby_minutes": (other.t - r.t) * 1440
                if other is not None
                else np.nan,
                "difference_uas": (r.res - other.res) * 1e3
                if other is not None
                else np.nan,
            }
        )
    return stats, results


if __name__ == "__main__":
    cases = [analyze(k) for k in [True, False]]
    for n, t in [
        ("test", [k[0] for k in cases]),
        ("visits", [row for _, rows in cases for row in rows]),
    ]:
        df = pd.DataFrame(t)
        print(df.round(5).to_string(index=False))
        df.to_csv("centroid_" + n + ".csv", index=False, float_format="%.9g")
