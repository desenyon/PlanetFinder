"""Reconcile Gaia IDs and isolate the TOI-707 neighborhood before phase tests."""

from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from astropy.coordinates import SkyCoord
from followup_fetch import read_group
from independent_flux import btjd
from retrieve import raw
from toi669_inputs import shape
from toi707_events import dt, mask
from toi707_inputs import CLOCK

CENTER = SkyCoord(98.72958333, -67.537275, unit="deg")
TARGET = 5280307324278203008


def acquire():
    raw.mkdir(exist_ok=True)
    frames = {}
    files = pd.read_csv(
        Path(__file__).resolve().with_name("toi707_gaia.tsv"), sep="\t"
    ).set_index("product")
    for key in ["Astrometry", "Photometry", "phot", "ccd", "rv"]:
        row = files.loc[key]
        path = raw / f"g707_{key}_{row.sha256[:12]}.parquet"
        if not path.exists():
            data = read_group(row)
            if key == "Astrometry":
                pos = data.select(["source_id", "ra", "dec"]).to_pandas()
                sep = SkyCoord(pos.ra, pos.dec, unit="deg").separation(CENTER).arcsec
                ids = pos.loc[sep < 25, "source_id"]
            else:
                ids = frames["Astrometry"].source_id
            pq.write_table(
                data.filter(pc.is_in(data["source_id"], value_set=pa.array(ids))), path
            )
        frames[key] = pd.read_parquet(path)
        assert TARGET in frames[key].source_id.values
        print(key, len(frames[key]), flush=True)
    return frames


def identify(d):
    from toi707_pixels import HOST, near

    field = (
        d["Astrometry"]
        .merge(d["Photometry"][["source_id", "phot_g_mean_mag"]], validate="one_to_one")
        .set_index("source_id")
    )
    old = near().loc[HOST]
    row = field.loc[TARGET]
    ref = SkyCoord(old.ra, old.dec, unit="deg")
    ref = ref.spherical_offsets_by(
        (row.ref_epoch - 2016) * old.pmra * u.mas,
        (row.ref_epoch - 2016) * old.pmdec * u.mas,
    )
    positions = SkyCoord(field.ra, field.dec, unit="deg")
    field["separation_as"] = ref.separation(positions).arcsec
    assert field.separation_as.idxmin() == TARGET and row.ref_epoch == 2017.5
    assert (
        field.separation_as.min() < 0.01
        and np.hypot(row.pmra - old.pmra, row.pmdec - old.pmdec) < 0.2
    )
    assert abs(old.phot_g_mean_mag - row.phot_g_mean_mag) < 0.05 and row.in_gaia_source
    return field.sort_values("separation_as")[
        [
            "separation_as",
            "phot_g_mean_mag",
            "pmra",
            "pmdec",
            "ruwe",
            "in_gaia_source",
            "spurious_class",
            "quality_flag",
            "matched_transits",
            "sea_num_components",
        ]
    ].reset_index()


def coverage(d):
    p = d["phot"].copy()
    c = d["ccd"]
    target = p[p.source_id == TARGET]
    assert c.source_id.eq(TARGET).all() and len(c) == len(target)
    a = c.merge(target, on=["source_id", "transit_id"], validate="one_to_one")
    assert len(a) == len(c)
    err = 86400 * abs(np.nanmedian(np.stack(a.af_obs_time), axis=1) - a.g_obs_time)
    print("Largest detector median difference (seconds)", err.max())
    assert err.max() < 1
    p["time"] = btjd(p.g_obs_time, "TCB")
    p = p.sort_values(["source_id", "time", "transit_id"])
    p = p[(p.g_flux > 0) & (p.g_flux_error > 0) & (p.g_n_obs >= 5)].copy()
    p = p[~(p.groupby("source_id").time.diff().abs() < 5 / 86400)]
    results = []
    for source, rows in p.groupby("source_id"):
        t = rows.time.to_numpy()
        f = rows.g_flux.to_numpy(dtype=float)
        for name, clock in CLOCK.items():
            h = dt(t, clock)
            z = shape(t, clock)
            hit = z > 0
            good = mask(t, name, True)
            level = np.median(f[good]) if good.any() else np.nan
            loss = (1 - f / level) * 1e6
            sig = 1.4826 * np.median(abs(loss[good])) if good.sum() >= 10 else np.nan
            per = 1e6 * rows.g_flux_error.to_numpy(dtype=float) / level
            depth = error = np.nan
            if hit.any() and good.sum() >= 10:
                op = z / (z @ z)
                depth = op @ loss
                error = np.sqrt(
                    np.sum((op * np.maximum(per, sig)) ** 2)
                    + (1.253 * sig) ** 2 / good.sum()
                )
            results.append(
                {
                    "source_id": source,
                    "body": name,
                    "usable": len(t),
                    "in_event": sum(hit),
                    "margin_24min": sum(abs(h) < clock[2] / 2 + 0.4),
                    "nearest_h": h[np.argmin(abs(h))],
                    "baseline_mad_ppm": sig,
                    "depth_ppm": depth,
                    "error_ppm": error,
                }
            )
    return pd.DataFrame(results)


def velocities(d):
    rv = d["rv"].loc[d["rv"].source_id == TARGET]
    assert rv.source_id.eq(TARGET).all() and rv.transit_id.is_unique
    good = rv[rv.rv_validity_flag & (rv.radial_velocity_error > 0)]
    t = btjd(good.obs_time_rv, "TCB")
    y = 1000 * good.radial_velocity.to_numpy(dtype=float)
    y -= np.median(y)
    e = 1000 * good.radial_velocity_error.to_numpy(dtype=float)
    results = []
    for name, (period, epoch, h) in CLOCK.items():
        phase = 2 * np.pi * (t - epoch) / period
        z = -np.sin(phase)
        nuisance = [np.ones_like(t)]
        for other, (p, b, _) in CLOCK.items():
            if other != name:
                theta = 2 * np.pi * (t - b) / p
                nuisance.extend([np.sin(theta), np.cos(theta)])
        for model, basis in [
            ("offset", nuisance[:1]),
            ("joint", nuisance),
            ("joint_free", nuisance + [np.cos(phase)]),
        ]:
            design = np.column_stack([*basis, z])
            norm = design / e[:, None]
            assert np.linalg.matrix_rank(norm) == norm.shape[1]
            op = np.linalg.pinv(norm) / e
            fit = op @ y
            resid = (y - design @ fit) / e
            red = resid @ resid / (len(t) - len(fit))
            sig = np.linalg.norm(op[-1] * e) * max(1, np.sqrt(red))
            shifts = [op[-1] @ (y + i * z) - fit[-1] for i in (-1, 1)]
            results.append(
                {
                    "body": name,
                    "model": model,
                    "visits": len(rv),
                    "valid": len(t),
                    "span_days": np.ptp(t),
                    "median_unc_ms": np.median(e),
                    "K_ms": fit[-1],
                    "sigma_ms": sig,
                    "reduced_chi2": red,
                    "inject_negative": shifts[0],
                    "inject_positive": shifts[1],
                }
            )
    return pd.DataFrame(results)


if __name__ == "__main__":
    d = acquire()
    for label, table in [
        ("field", identify(d)),
        ("epochs", coverage(d)),
        ("velocity", velocities(d)),
    ]:
        table.to_csv(f"toi707_gaia_{label}.csv", index=False, float_format="%.12g")
        print(
            table[table.source_id == TARGET].round(3).to_string(index=False)
            if "source_id" in table
            else table.head(3).round(3).to_string(index=False)
        )
