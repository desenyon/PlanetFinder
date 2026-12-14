"""Measure common HIRES drift using other stars, with held-out night predictions."""

import numpy as np
import pandas as pd
from survey_inputs import near, read
from survey_test import columns
from toi669_inputs import E, P
from toi669_prediction import predictive
from toi669_rv import curves, data, fit


def comparison_panel(d):
    stars, rv, known, _, nea, _ = read()
    tess = stars.set_index("TKS")["TIC ID"]
    use = rv[(rv.Inst == "HIRES") & (rv.TKS != "T000669")]
    dates = d.night.unique()
    # A 3 m/s common shift with the candidate period at every observatory
    # night. Use the target times on target nights and the UT midpoint elsewhere.
    centers = pd.to_datetime(use.night).map(pd.Timestamp.to_julian_date) + 0.5 - 2457000
    lookup = d.groupby("night").t.mean()
    times = use.night.map(lookup).fillna(centers)
    use = use.assign(test=-3 * np.sin(2 * np.pi * (times - E) / P))
    panels = []
    for name, g in use.groupby("TKS"):
        if g.night.nunique() < 20:
            continue
        periods = list(known.loc[known.TKS == name, "Per"].dropna())
        for period in nea.loc[nea.tic == tess[name], "pl_orbper"].dropna():
            if not near(period, periods, False):
                periods.append(period)
        t = g.t.to_numpy()
        x = columns(t, np.zeros(len(t), dtype=int), periods)
        y = g.RVel.to_numpy()
        model = np.column_stack((y, y + g.test.to_numpy()))
        inv = 1 / np.sqrt(g.e_RVel.to_numpy() ** 2 + 2**2)
        xi = x * inv[:, None]
        proj = np.linalg.pinv(xi)
        err = inv[:, None] * model - xi @ (proj @ (inv[:, None] * model))
        nights = g.night.to_numpy()
        panel = np.full((len(dates), 2), np.nan)
        for k, date in enumerate(dates):
            i = nights == date
            if not i.any():
                continue
            # Block deletion formula. The reference model for this UTC date
            # uses no observations of this star from that date.
            loss = np.eye(sum(i)) - xi[i] @ proj[:, i]
            if np.linalg.cond(loss) > 1e9 or np.linalg.eigvalsh(loss).min() < 1e-6:
                continue
            delta = np.linalg.solve(loss, err[i]) / inv[i, None]
            direct = np.linalg.lstsq(xi[~i], inv[~i, None] * model[~i], rcond=None)[0]
            np.testing.assert_allclose(
                delta, model[i] - x[i] @ direct, rtol=1e-6, atol=1e-6
            )
            panel[k] = np.median(delta, axis=0)
        panels.append(panel)
    return np.array(panels)


def analyze():
    d = data()
    dates, index = np.unique(d.night, return_inverse=True)
    np.testing.assert_array_equal(dates, d.night.unique())
    allstars = comparison_panel(d)
    n = np.isfinite(allstars[:, :, 0]).sum(axis=0)
    if n.min() < 3:
        raise ValueError("Insufficient comparison stars, rebuild the matched sample")
    active = allstars[np.isfinite(allstars[:, :, 0]).any(axis=1)]
    delta, delta_injected = np.nanmedian(active, axis=0)[index].T
    t = d.t.to_numpy()
    y = d.RVel.to_numpy()
    noise = np.diag(d.e_RVel.to_numpy() ** 2 + 4)
    base, z, _ = curves(d)
    block = np.r_[0, np.cumsum(np.diff(t) > 50)]
    offsets = np.eye(1 + max(block))[block, 1:]
    x = np.column_stack([base, z])
    # Linear response with the same weights, holding the orbit design fixed.
    op = fit(x, np.eye(len(t)), noise)[0][-1]
    rng = np.random.default_rng(66923)
    boots = []
    for _ in range(100):
        samples = rng.integers(len(active), size=(50, len(active)))
        # Skip resamples missing all references for at least one night.
        test = active[samples, :, 0]
        ok = np.isfinite(test).any(axis=1).all(axis=1)
        boots.extend(np.nanmedian(test[ok], axis=1)[:, index] @ op)
    # The actual two visits on one night differ slightly in phase. For a
    # common-mode injection use the same nightly midpoint as the references.
    nightly_t = d.groupby("night").t.mean().to_numpy()[index]
    injected = -3 * np.sin(2 * np.pi * (nightly_t - E) / P)
    shared_gain = op @ (delta_injected - delta) / (op @ injected)
    rows = []
    for mode in ["none", "subtract", "scale", "seasons", "season_scale"]:
        obs = y - delta if mode == "subtract" else y
        design = base
        if mode.startswith("season"):
            design = np.column_stack([design, offsets])
        if "scale" in mode:
            design = np.column_stack([design, delta])
        full = np.column_stack([design, z])
        b, c, _ = fit(full, obs, noise)
        rec = fit(full, obs + 2.711 * z, noise)[0][-1] - b[-1]
        rows.append(
            {
                "mode": mode,
                "Kc_ms": b[-1],
                "se_c": np.sqrt(c[-1, -1]),
                "Kb_ms": b[2],
                "se_b": np.sqrt(c[2, 2]),
                "scale": b[-2] if "scale" in mode else float(mode == "subtract"),
                "scale_error": np.sqrt(c[-2, -2]) if "scale" in mode else np.nan,
                "injection_ms": rec,
            }
        )
    common = pd.DataFrame(
        [
            {
                "eligible": len(allstars),
                "contributing": len(active),
                "nights": len(dates),
                "minimum": n.min(),
                "median": np.median(n),
                "maximum": n.max(),
                "shift_K_ms": op @ delta,
                "bootstrap_draws": len(boots),
                "bootstrap_sd": np.std(boots, ddof=1),
                "lower": np.quantile(boots, 0.025),
                "upper": np.quantile(boots, 0.975),
                "injected_gain": shared_gain,
                "remainder_ms": op @ (y + injected - delta_injected),
            }
        ]
    )
    predictions = []
    for label, values in [
        ("uncorrected", y),
        ("subtract", y - delta),
        ("common", delta),
    ]:
        scores = (
            predictive(t, x, values[:, None], noise)
            - predictive(t, base, values[:, None], noise)
        )[:, 0]
        for k in range(block.max() + 1):
            i = block == k
            # As in cycle 22, season-only fits have no trend or b cosine.
            b, c, _ = fit(x[i][:, [0, 2, 4]], values[i], noise[i][:, i])
            counts = n[np.unique(index[i])]
            predictions.append(
                {
                    "series": label,
                    "first": d.night[i].iloc[0],
                    "nights": len(counts),
                    "ref_min": counts.min(),
                    "ref_median": np.median(counts),
                    "Kc_ms": b[-1],
                    "se_c": np.sqrt(c[-1, -1]) if label != "common" else np.nan,
                    "delta_predictive_loglike": scores[k]
                    if label != "common"
                    else np.nan,
                }
            )
    return {
        "common": common,
        "corrections": pd.DataFrame(rows),
        "season": pd.DataFrame(predictions),
    }


if __name__ == "__main__":
    for key, tab in analyze().items():
        tab.to_csv("keck669_" + key + ".csv", index=False, float_format="%.10g")
        print(tab.round(4).to_string(index=False))
