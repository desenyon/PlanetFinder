"""Influence and telluric tests at four fixed TOI-669 blend predictions."""

import numpy as np
import pandas as pd
from moving669_orders import CORE, DX, FULL, PAD, C, project, shape
from moving669_red import apply
from sky42 import sky
from sky42_test import BASE, CubicSpline, broaden, collect, inject, ratio, tracks


def atmospheric(mid, tell, velocity):
    # A featureless source with the terrestrial spectrum observed through
    # different heliocentric corrections. Scale is illustrative.
    transmission = tell(mid * np.exp((FULL[None, :] - velocity[:, None]) / C))
    return np.stack([shape(row)[PAD:-PAD] for row in transmission])


def vectors(base, raised, pattern, air, mask, velocity, mode):
    p = np.median(base, axis=0)
    g = np.gradient(p, DX)
    u = CORE / 1200
    x = np.column_stack(
        [np.ones(len(u)), u, u * u, p, u * p, p * u * u, g, u * g, np.gradient(g, DX)]
    )
    q = np.linalg.qr(x[mask])[0]
    v = project((base - p)[:, mask], q)
    sd = 1.4826 * np.median(abs(v), axis=1)
    valid = abs(v) < 5 * sd[:, None]
    arrays = np.stack(
        [
            apply(a[:, mask], q, valid, sd**-2) / sd[:, None]
            for a in [base, raised, pattern, air]
        ]
    )
    if mode in ("linear", "quadratic", "atmosphere"):
        # Residualize the measured series and the injected and predicted
        # line patterns at every pixel using the identical weighted model.
        degree = 1 if mode == "linear" else 2
        cols = np.column_stack([velocity**k for k in range(degree + 1)]) / sd[:, None]
        qtime = np.linalg.qr(cols)[0]
        arrays -= qtime @ (qtime.T @ arrays)
    if mode == "atmosphere":
        # Allow the terrestrial absorption strength to change per exposure.
        a = arrays[3].copy()
        arrays -= (
            np.sum(arrays * a, axis=2)[:, :, None] * a / np.sum(a * a, axis=1)[:, None]
        )
    z, added, m, residual_sky = arrays
    sky_response = np.sum(m * residual_sky)
    cross = (z / sd[:, None]) @ (m * sd[:, None]).T
    return (
        np.stack([np.sum(p * m, axis=1) for p in [z, added - z, m]]),
        sky_response,
        cross,
    )


def summarize(rows, exposure, ppm):
    pieces, sky_value, matrices = zip(*rows)
    num, inc, den = np.sum(pieces, axis=0)
    scale = ppm / inc.sum()
    out = scale * num.sum()
    gain = inc.sum() * 1e6 / ppm / den.sum()
    white = abs(scale) * np.sqrt(den.sum())
    change = scale * (num - out * inc / ppm)
    visit = np.linalg.norm(change) * np.sqrt(len(num) / (len(num) - 1))
    groups = exposure.block.to_numpy()
    # The same season-restricted permutation is applied to all regions.
    matrix = sum(matrices) * scale
    np.testing.assert_allclose(np.trace(matrix), out, atol=1.0e-6)
    rng = np.random.default_rng(3291)
    idx = np.tile(np.arange(len(num)), (1999, 1))
    for season_id in np.unique(groups):
        keep = np.where(groups == season_id)[0]
        idx[:, keep] = rng.permuted(idx[:, keep], axis=1)
    null = matrix[np.arange(len(num)), idx].sum(axis=1)
    permutation = np.std(null, ddof=1)
    totals = pd.Series(change).groupby(groups).sum()
    season = np.linalg.norm(totals) * np.sqrt(len(totals) / (len(totals) - 1))
    left = ppm * (num.sum() - num) / (inc.sum() - inc)
    byseason = [
        ppm * num[groups != g].sum() / inc[groups != g].sum() for g in np.unique(groups)
    ]
    return {
        "light_ppm": out,
        "gain": gain,
        "sky_ppm": scale * sum(sky_value),
        "formal": white,
        "night": visit,
        "season": season,
        "permutation": permutation,
        "scale_ppm": max(white, visit, season, permutation),
        "omit_night_min": left.min(),
        "omit_night_max": left.max(),
        "omit_season_min": min(byseason),
        "omit_season_max": max(byseason),
    }


def subsets(keep, mid):
    yield "whole", keep
    if mid not in [7132, 7588]:
        return
    w = mid * np.exp(CORE / C)
    lo, hi = w[keep].min(), w[keep].max()
    for name, ok in [
        ("blue", w < (lo + hi) / 2),
        ("red", w >= (lo + hi) / 2),
        ("cut5", w < hi - 5),
        ("cut10", w < hi - 10),
    ]:
        yield name, keep & ok


def run():
    visits, bands = collect()
    ids = sorted(set.intersection(*(set(a[0]) for a in bands.values())))
    exposure = visits.iloc[ids]
    assert len(ids) == 55
    candidates = pd.read_csv(BASE / "moving669_rotating_eclipse.csv").query(
        "line_ok and regime=='expanded' and total_loss<=9"
    )
    tell = sky()
    velocity = (
        pd.read_csv("sky42_orders.csv")
        .query("mid==7132")
        .set_index("index")
        .loc[ids]
        .helio.to_numpy()
    )
    airs = {mid: atmospheric(mid, tell, velocity) for mid in bands}
    output = []
    for r in candidates.itertuples():
        for sign in [1, -1]:
            z = tracks(
                exposure.t.to_numpy(), np.array([[1, sign * r.K_kms, r.offset_kms]])
            )[0]
            ppm = r.low_ppm
            data = {}
            for mid, (available, guide, model, mask) in bands.items():
                group = {k: available[k] for k in ids}
                base = np.stack([a[0] for a in group.values()])
                source = CubicSpline(FULL, broaden(model, r.rotation_kms))
                color = ratio(mid, 3700)
                added = inject(group, mid, z, source, color, ppm * 1e-6, guide, mask)
                pattern = source(CORE - z[:, None]) * color
                for label, keep in subsets(mask, mid):
                    modes = (
                        ["base", "linear", "quadratic", "atmosphere"]
                        if label == "whole"
                        else ["base", "atmosphere"]
                    )
                    for mode in modes:
                        stats = vectors(
                            base, added, pattern, airs[mid], keep, velocity, mode
                        )
                        data.setdefault((mode, label), {})[mid] = stats
            for (mode, label), orders in data.items():
                groups = {str(k): [value] for k, value in orders.items()}
                if label == "whole":
                    groups["all"] = list(orders.values())
                    groups.update(
                        {
                            f"omit{k}": [
                                value for key, value in orders.items() if key != k
                            ]
                            for k in orders
                        }
                    )
                for key, subset in groups.items():
                    fit = summarize(subset, exposure, ppm)
                    output.append(
                        dict(
                            rotation=r.rotation_kms,
                            offset=r.offset_kms,
                            sign=sign,
                            model=mode,
                            region=key,
                            cut=label,
                            minimum_ppm=ppm,
                            **fit,
                        )
                    )
    return pd.DataFrame(output)


if __name__ == "__main__":
    d = run()
    d.to_csv("sky43_stress.csv", index=False, float_format="%.10g")
    select = d[(d.sign == 1) & (d.region == "all")]
    print(
        select[
            ["rotation", "offset", "model", "light_ppm", "gain", "sky_ppm", "scale_ppm"]
        ]
        .round(3)
        .to_string(index=False)
    )
