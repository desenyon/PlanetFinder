"""Gaia CCD positions in the DR4 tangent plane, in east and north mas."""

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from gaia_windows import SID, read
from retrieve import raw


def origin():
    field = pd.read_csv(raw / "field")
    return field[field.source_id == SID].iloc[0]


def location(t):
    star = origin()
    a, b = np.deg2rad([star.ra, star.dec])
    tangent = np.array(
        [
            [-np.sin(a), np.cos(a), 0],
            [-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)],
        ]
    )
    pm = np.array([star.pmra, star.pmdec])
    earth = get_body_barycentric("earth", t).xyz.to_value("au")
    return (
        np.multiply.outer(t.tcb.jyear - star.ref_epoch, pm)
        - star.parallax * (tangent @ earth).T
    )


def track(d):
    a = read("ast")
    s = origin()
    np.testing.assert_allclose(a[["ra0", "dec0"]].values - [s.ra, s.dec], 0, atol=1e-9)
    angle = np.deg2rad(d.angle.to_numpy())
    u, v = np.sin(angle), np.cos(angle)
    rot = np.stack([np.stack([u, -v], axis=1), np.stack([v, u], axis=1)], axis=1)
    sky = np.einsum("nij,nj->ni", rot, np.stack(d.centroid))
    ast = a.iloc[d.visit]
    factor = np.einsum(
        "nij,nj->ni", rot, ast[["parallax_factor_al", "parallax_factor_ac"]].to_numpy()
    )
    time = Time(
        2010.0
        + (d.time.to_numpy() + ast.obs_time_bary_corr.to_numpy() / 8.64e13) / 365.25,
        format="jyear",
        scale="tcb",
    )
    model = (time.jyear - s.ref_epoch)[:, None] * np.array(
        [s.pmra, s.pmdec]
    ) + s.parallax * factor
    ref = location(Time("2019-10-15T10:37:00", scale="utc"))
    delta = np.linalg.norm(sky - model, axis=1)
    check = np.linalg.norm(model - location(time), axis=1)
    assert delta.max() < 1 and check.max() < 0.2
    result = {
        "east_ref_mas": ref[0],
        "north_ref_mas": ref[1],
        "span_mas": np.linalg.norm(sky[0] - sky[-1]),
        "max_ccd_difference_mas": delta.max(),
        "max_geocenter_difference_mas": check.max(),
    }
    return ref - sky, result
