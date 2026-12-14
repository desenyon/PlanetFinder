"""One resolved pre-TESS transit window in Gaia DR4 and the independent RV limit."""

from pathlib import Path

import numpy as np
import pandas as pd
from gaia669_fetch import HOST, STARS
from ground import phase
from independent_flux import btjd
from toi669_inputs import CLOCK, E, P, raw, shape
from toi669_rv import curves, fit

MEASURE = Path(__file__).resolve().parents[1] / "measurements"


def read(key):
    return pd.read_parquet(raw / f"gaia669_{key}.parquet")


def field():
    d = read("phot")
    target = d[d.source_id == HOST].copy()
    ccd = read("ccd")
    assert len(ccd) == len(target) == 60 and ccd.source_id.eq(HOST).all()
    joined = target.merge(
        ccd[["transit_id", "af_flux", "af_obs_time"]],
        on="transit_id",
        validate="one_to_one",
    )
    assert len(joined) == 60
    time = np.nanmedian(np.stack(joined.af_obs_time), axis=1)
    assert np.max(abs(time - joined.g_obs_time)) < 1 / 86400
    # Use the median of normalized detector fluxes for a sensitivity check.
    # They come from the same crossings as the published G-band flux.
    f = np.stack(joined.af_flux).astype(float)
    f[f <= 0] = np.nan
    med = np.nanmedian(f / np.nanmedian(f, axis=0), axis=1)
    z = pd.Series(med, index=joined.transit_id)
    d["ccd_flux"] = d.transit_id.map(z)
    d["t"] = btjd(d.g_obs_time, "TCB")
    d = d.sort_values(["source_id", "t", "transit_id"])
    same = d.groupby("source_id").t.diff().abs() < 5 / 86400
    d = d[~same & (d.g_flux > 0) & (d.g_flux_error > 0) & (d.g_n_obs >= 5)].copy()
    d["off"] = np.logical_and.reduce(
        [abs(phase(d.t, *clock[:2])) > clock[2] / 2 + 0.35 for clock in CLOCK.values()]
    )
    return d


def mad(z):
    return 1.4826 * np.nanmedian(abs(z - np.nanmedian(z)))


def estimate(d, clock, col):
    # All three passbands are measured within seconds of the G time.
    a = d.dropna(subset=[col + "_flux"])
    t = a.t.to_numpy()
    mask = a.off.to_numpy()
    f = a[col + "_flux"].to_numpy(dtype=float)
    level = np.median(f[mask])
    loss = (1 - f / level) * 1e6
    scatter = mad(loss[mask])
    z = shape(t, clock)
    hit = z > 0
    error = (
        a[col + "_flux_error"].to_numpy(dtype=float) * 1e6 / level
        if col != "ccd"
        else np.full(len(f), scatter)
    )
    sigma = np.maximum(scatter, error)
    # Equal exposure weights for paired measurements. Do not let one
    # exceptionally small pipeline error decide the result.
    op = z / (z @ z)
    depth = op @ loss
    pair = np.nan
    trials = 0
    if sum(hit) == 2 and abs(np.diff(t[hit]).item() * 24 - 1.776) < 0.01:
        # Non-overlapping pairs with Gaia's short field-to-field separation.
        # Rank using the actual template at the two candidate times.
        pairs = []
        for j in range(len(t) - 1):
            if mask[j] and mask[j + 1] and abs((t[j + 1] - t[j]) * 24 - 1.776) < 0.01:
                pairs.append(op[hit] @ loss[j : j + 2])
        trials = len(pairs)
        pair = (1 + sum(np.array(pairs) >= depth)) / (1 + trials)
    return {
        "rows": len(t),
        "hits": sum(hit),
        "events": len(np.unique(np.rint((t[hit] - clock[1]) / clock[0]))),
        "depth_ppm": depth,
        "white_floor_ppm": np.linalg.norm(op * sigma),
        "coherent_floor_ppm": op @ sigma,
        "control_mad_ppm": scatter,
        "pairs": trials,
        "rank_tail": pair,
        "injected_ppm": op @ (loss + 484 * z) - depth,
    }


def neighbors(d):
    pixels = pd.read_csv(MEASURE / "toi669_pixels.csv")
    pixels = pixels[
        (pixels["sample"] == "c") & (pixels.background == "constant")
    ].set_index("tic")
    transits = pd.read_csv(MEASURE / "toi669_transits.csv")
    sap = transits.query("label=='c' and sample=='isolated' and series=='sap'").iloc[0]
    rows = []
    for tic, sid in STARS.items():
        if sid == HOST:
            continue
        star = d[d.source_id == sid]
        t = star.t.to_numpy()
        flux = star.g_flux.to_numpy(dtype=float)
        baseline = star.off.to_numpy()
        level = np.median(flux[baseline])
        loss = 1 - flux / level
        sigma = np.maximum(
            mad(loss[baseline]), star.g_flux_error.to_numpy(dtype=float) / level
        )
        hit = shape(t, CLOCK["c"]) > 0
        # A conservative sensitivity proxy, using the noisiest limiting
        # terms per visit, not the precision of a stacked time series.
        upper = np.maximum(loss[hit], 0) + 3 * sigma[hit]
        minimum = []
        for dt in np.linspace(-0.25, 0.25, 101):
            template = shape(t[hit], (P, E + dt / 24, CLOCK["c"][2]))
            minimum.append(np.min(upper / np.maximum(template, 1e-8)))
        shifted = max(minimum)
        ratio = 10 ** (-0.4 * (pixels.loc[tic, "Tmag"] - pixels.loc[124573851, "Tmag"]))
        # Use 100% of the contaminant flux relative to 100% of the host,
        # or the largest measured aperture ratio. Ignore other dilution.
        full = 1e6 * ratio
        max_ppm = pixels.loc[tic, "max_blend_ppm"]
        rows.append(
            {
                "tic": tic,
                "sep_arcsec": pixels.loc[tic, "sep_arcsec"],
                "crossings": len(t),
                "hits": sum(hit),
                "largest_G_loss_pct": max(loss[hit]) * 100,
                "required_full_pct": 100 * sap.depth / full,
                "required_aperture_pct": 100 * sap.depth / max_ppm,
                "nominal_limit_pct": 100 * minimum[50],
                "shifted_limit_pct": 100 * shifted,
                "shifted_aperture_ppm": max_ppm * shifted,
                "min_color_factor": (sap.depth - 2 * sap.scaled_error)
                / (max_ppm * shifted),
            }
        )
    return pd.DataFrame(rows)


def velocities():
    d = read("rv")
    assert d.source_id.eq(HOST).all() and d.transit_id.is_unique
    d = d.loc[d.rv_validity_flag & (d.radial_velocity_error > 0)].copy()
    d["t"] = btjd(d.obs_time_rv, "TCB")
    y = (d.radial_velocity.to_numpy(dtype=float) - 52) * 1e3
    v = np.diag((d.radial_velocity_error.to_numpy(dtype=float) * 1e3) ** 2)
    x, z, _ = curves(d)
    design = np.column_stack([x, z])
    b, c, _ = fit(design, y, v)
    check = fit(design, y + 2.711 * z, v)[0][-1] - b[-1]
    return pd.DataFrame(
        [
            {
                "visits": len(y),
                "Kc_ms": b[-1],
                "error_ms": np.sqrt(c[-1, -1]),
                "injected_ms": check,
                "median_error_ms": np.median(np.sqrt(np.diag(v))),
            }
        ]
    )


if __name__ == "__main__":
    d = field()
    host = d[d.source_id == HOST]
    rows = []
    for name, clock in [
        ("c", CLOCK["c"]),
        ("alternate", (9.52926, 2989.9040, 2.88914)),
        ("b", CLOCK["b"]),
    ]:
        for col in ["g", "ccd", "bp", "rp"]:
            rows.append(dict(clock=name, band=col, **estimate(host, clock, col)))
    for key, tab in [
        ("light", pd.DataFrame(rows)),
        ("neighbors", neighbors(d)),
        ("velocity", velocities()),
    ]:
        print(tab.round(4).to_string(index=False))
        tab.to_csv("gaia669_" + key + ".csv", index=False, float_format="%.10g")
