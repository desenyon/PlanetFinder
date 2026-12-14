"""Independent along-scan position test at the two TOI-669 Gaia crossings."""

from itertools import combinations

import numpy as np
import pandas as pd
from centroid_shift import slope
from gaia669_fetch import HOST, fetch
from gaia_scan import OFFSET, psf
from gaia_windows import windows_for
from independent_flux import btjd
from toi669_inputs import CLOCK, raw, shape
from toi707_events import dt
from transit_centroid import fit

RADII = np.array([10, 25, 50, 75, 100, 150, 200, 250, 300])
SKY = (RADII[:, None, None] * OFFSET[None, :, :]).reshape(-1, 2)


def read():
    fetch("gaia669_images.tsv")
    im, ast = [
        pd.read_parquet(raw / f"gaia669_{name}.parquet")
        .sort_values("transit_id")
        .reset_index(drop=True)
        for name in ["img", "ast"]
    ]
    assert (
        im.source_id.eq(HOST).all()
        and ast.source_id.eq(HOST).all()
        and im.transit_id.eq(ast.transit_id).all()
    )
    return im, ast


def visits(ast, strict=True):
    rows = []
    for i, r in enumerate(ast.itertuples()):
        if not np.isfinite(r.obs_time_bary_corr):
            continue
        j = np.arange(10)
        ok = (j >= 1) & r.used_by_agis_al
        if strict:
            ok &= (j >= 2) & (r.gates <= 15) & (r.ccd_proc_flags == 0)
        if sum(ok) < 4:
            continue
        days = (r.obs_time_tcb[ok].astype(float) + r.obs_time_bary_corr) / 8.64e13
        time = btjd(days, "TCB")
        ang = np.deg2rad(r.scan_pos_angle[ok])
        u, v = np.sin(ang), np.cos(ang)
        yrs = days / 365.25 - 7.5
        X = np.column_stack(
            [u, v, u * yrs, v * yrs, np.full(sum(ok), r.parallax_factor_al)]
        )
        sd = np.hypot(
            r.centroid_pos_error_al[ok].astype(float), r.agis_source_excess_noise
        )
        y = r.centroid_pos_al[ok]
        assert np.min(sd) > 0 and np.isfinite(y + time + ang).all()
        w = sd**-2
        rows.append(
            {
                "visit": i,
                "id": r.transit_id,
                "t": np.average(time, weights=w),
                "y": np.average(y, weights=w),
                "design": np.average(X, axis=0, weights=w),
                "angle": np.rad2deg(np.mean(ang)),
                "err": w.sum() ** -0.5,
                "n": sum(ok),
                "weights": w / w.sum(),
                "ccd": j[ok],
            }
        )
    a = pd.DataFrame(rows).sort_values(["t", "id"])
    a = a[~(a.t.diff().abs() < 5 / 86400)].copy()
    a["group"] = np.cumsum(np.diff(a.t, prepend=a.t.iloc[0]) > 1)
    a = a[abs(dt(a.t, CLOCK["b"])) > CLOCK["b"][2] / 2 + 0.25].copy()
    a["dt"] = dt(a.t, CLOCK["c"])
    a["hit"] = abs(a.dt) < CLOCK["c"][2] / 2
    d = fit(a.reset_index(drop=True))
    assert d.hit.sum() == 2 and d.loc[d.hit, "group"].nunique() == 1
    return d


def controls(d):
    hits = d[d.hit]
    gap = np.diff(hits.t)[0]
    # At most one pair from each group. Require the same scan direction.
    pairs = []
    for g, grp in d[~d.test].groupby("group"):
        candidates = []
        for a, b in combinations(grp.itertuples(), 2):
            delta = abs(b.t - a.t - gap) * 24
            if delta < 1 and np.cos(np.deg2rad(b.angle - a.angle)) > np.cos(
                np.deg2rad(2)
            ):
                candidates.append((delta, a.res, b.res))
        if candidates:
            pairs.append(min(candidates)[1:])
    return np.array(pairs)


def response(d, im, ast):
    use = im.g_class.eq(0)
    orig = np.flatnonzero(use)
    t = (im.transit_id.to_numpy()[orig] >> 17) * 0.0002048
    orig = orig[np.r_[True, np.diff(t) > 5]]
    windows, _ = windows_for(
        im.iloc[orig].reset_index(drop=True), ast.iloc[orig].reset_index(drop=True)
    )
    windows["visit"] = orig[windows.visit.to_numpy()]
    # Exclude the entire group and any duplicate or otherwise rejected visit.
    kernel = psf(windows[windows.visit.isin(d.loc[~d.test, "visit"])])
    output = []
    for r in d[d.hit].itertuples():
        obs = windows[windows.visit == r.visit].set_index("j")
        img = im.iloc[r.visit]
        jac = []
        for j in r.ccd:
            matrix = np.array(
                [
                    [img.sample_size_al[j], img.shear_term_al[j]],
                    [img.shear_term_ac[j], img.sample_size_ac[j]],
                ]
            )
            jac.append(slope(kernel, obs.loc[j], matrix, SKY))
        output.append(np.average(jac, axis=0, weights=r.weights))
    return np.stack(output, axis=1)


def run():
    im, ast = read()
    crossing = []
    values = []
    simulations = []
    for strict in [True, False]:
        d = visits(ast, strict)
        hits = d[d.hit]
        obs = hits.res.to_numpy()
        ref = controls(d)
        print(
            "visit count, test group, pairs", len(d), sum(d.test), len(ref), flush=True
        )
        assert len(ref) >= 5
        for row in hits.itertuples():
            crossing.append(
                {
                    "strict": strict,
                    "transit_id": row.id,
                    "btjd": row.t,
                    "offset_h": row.dt,
                    "angle_deg": row.angle,
                    "detectors": row.n,
                    "formal_uas": row.err * 1e3,
                    "residual_uas": row.res * 1e3,
                }
            )
        axes = np.stack(hits.design)[:, :2]
        angles = np.degrees(np.arccos(np.clip(axes[0] @ axes[1], -1, 1)))
        if strict:
            empirical = response(d, im, ast)
        for shift in [0, -0.5, 0.5]:
            depth = shape(hits.t.to_numpy() - shift / 24, CLOCK["c"])
            op = depth / (depth @ depth)
            signal = obs @ op * 1e3
            null = ref @ op * 1e3
            cutoff = max(abs(null))
            tail = (1 + sum(abs(null) >= abs(signal))) / (1 + len(null))
            v = np.array(list(d.loc[~d.test, "res"])) * 1e3
            values.append(
                {
                    "strict": strict,
                    "shift_h": shift,
                    "visits": len(d),
                    "withheld": d.test.sum(),
                    "control_groups": d[~d.test].group.nunique(),
                    "control_rms": np.sqrt(np.mean(v**2)),
                    "pairs": len(null),
                    "angle_diff": angles,
                    "condition": np.linalg.cond(axes),
                    "projected_uas": signal,
                    "pair_rms": np.sqrt(np.mean(null**2)),
                    "limit_uas": cutoff,
                    "rank_tail": tail,
                }
            )
            if not strict:
                continue
            for ppm in [484, 409]:
                model = depth * ppm * 1e-6
                for name, template in [
                    ("ideal", -SKY @ axes.T / (1 - model)),
                    ("window", empirical),
                ]:
                    expected = (template * model) @ op * 1e3
                    for radius, pred in zip(RADII, expected.reshape(len(RADII), -1)):
                        recovery = np.mean(abs(null[:, None] + pred) > cutoff, axis=0)
                        simulations.append(
                            {
                                "shift_h": shift,
                                "depth_ppm": ppm,
                                "model": name,
                                "radius_mas": radius,
                                "angles": len(pred),
                                "largest_uas": max(abs(pred)),
                                "median_uas": np.median(abs(pred)),
                                "limit_uas": cutoff,
                                "mean_recovery": recovery.mean(),
                                "best_recovery": recovery.max(),
                                "worst_recovery": recovery.min(),
                                "outside_empirical_range": sum(
                                    abs(signal - pred) > cutoff
                                ),
                            }
                        )
    for name, rows in [
        ("crossings", crossing),
        ("projection", values),
        ("sensitivity", simulations),
    ]:
        a = pd.DataFrame(rows)
        a.to_csv("centroid669_" + name + ".csv", index=False, float_format="%.12g")
        print(a.head(5).round(3).to_string(index=False))


if __name__ == "__main__":
    run()
