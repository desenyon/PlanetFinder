"""Model resolved catalog neighbors in TESS and test Gaia epochs separately."""

import json

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from independent_flux import E, H, P, btjd, hip, phase, raw
from legacy_epochs import clock, fit, shape
from pixel import frames
from prf import register


def stars():
    d = (
        pd.DataFrame(json.loads((raw / "hiptic").read_bytes())["data"])
        .sort_values("dstArcSec")
        .reset_index(drop=True)
    )
    assert len(d) == 32 and d.ID.iloc[0] == 164767175
    assert d.Tmag.notna().all()
    return d


def offsets(d, year):
    # TIC coordinates are at J2000. PM in RA includes cos(dec).
    dec = d.dec.to_numpy()
    years = year - 2000
    a = d.ra.to_numpy() + d.pmRA.fillna(0).to_numpy() * years / (
        3.6e6 * np.cos(np.deg2rad(dec))
    )
    b = dec + d.pmDEC.fillna(0).to_numpy() * years / 3.6e6
    pos = SkyCoord(a, b, unit="deg")
    return np.array([v.arcsec for v in pos[0].spherical_offsets_to(pos)]).T


def dilution(d):
    rows = []
    shifts = np.array([(x, y) for x in [0, -2, 2] for y in [0, -2, 2]])
    for f in frames("hip"):
        sector, t = f[:2]
        pos = offsets(d, Time(np.median(t) + 2457000, format="jd", scale="tdb").jyear)
        coords = (pos[:, None, :] + shifts[None, :, :]).reshape(-1, 2)
        amp, psf = register(f, coords)
        with fits.open(raw / f"hip_s{sector:04}_tp.fits") as h:
            aperture = (h[2].data.ravel() & 2) > 0
            crowd = h[1].header["CROWDSAP"]
            frac = h[1].header["FLFRCSAP"]
        # Set negative interpolated sidelobes to zero. The host flux alone
        # bounds the denominator from below. Divide by CROWDSAP as a precaution.
        capture = (
            np.maximum(psf[:, aperture], 0).sum(axis=1).reshape(len(d), len(shifts))
        )
        reference = capture[0, 0]
        assert amp > 0 and abs(reference - frac) < 0.05 and 0.99 < crowd <= 1
        ratio = 10 ** (-0.4 * (d.Tmag - d.Tmag.iloc[0])).to_numpy()
        nominal = 1e6 * ratio * capture[:, 0] / reference / crowd
        stress = 2e6 * ratio * capture.max(axis=1) / capture[0].min() / crowd
        assert np.isclose(nominal[0] * crowd, 1e6)
        for k in range(1, len(d)):
            rows.append(
                {
                    "sector": sector,
                    "tic": d.ID.iloc[k],
                    "sep_arcsec": np.linalg.norm(pos[k]),
                    "delta_tmag": d.Tmag.iloc[k] - d.Tmag.iloc[0],
                    "host_fraction": reference,
                    "crowding": crowd,
                    "full_ppm": nominal[k],
                    "stress_ppm": stress[k],
                }
            )
    return pd.DataFrame(rows)


def epochs(s, g, reference):
    # Exclude observations too sparse to meet the same Gaia G cut as the host.
    ok = (
        np.isfinite(g.g_flux + g.g_flux_error + g.g_obs_time)
        & (g.g_flux_error > 0)
        & (g.g_n_obs >= 5)
    )
    v = g[ok]
    t = btjd(v.g_obs_time, "TCB")
    assert abs(np.nanmedian(v.g_mag) - s.GAIAmag) < 0.15
    keep = np.ones(len(t), bool)
    for k in ["b", "c"]:
        p, e, h = hip[k]
        keep &= abs(phase(t, p, e)) > h / 2 + 0.25
    t = t[keep]
    y = v.g_flux.to_numpy(float)[keep]
    med = np.median(y)
    y = (1 - y / med) * 1e6
    w = (v.g_flux_error.to_numpy(float)[keep] / med * 1e6) ** -2
    x = phase(t, P, E)
    n = np.rint((t - E) / P).astype(int)
    inside = abs(x) < H / 2
    model = shape(x)
    a, se = fit(y, w, model)
    inj = fit(y + 1e5 * model, w, model)[0] - a
    A = np.stack([np.ones(len(n)), n], axis=1)
    sigma = np.sqrt(((A @ clock()) * A).sum(axis=1))
    central = abs(x) < H / 2 - 0.08 * H - 3 * sigma / 60
    controls = []
    for dt in np.arange(1, 501) * P / 501:
        if min(dt, P - dt) * 24 < 1.16 * H:
            continue
        xx = phase(t, P, E + dt)
        if (abs(xx) < H / 2).sum() < inside.sum():
            continue
        dep, sig = fit(y, w, shape(xx))
        if np.isfinite(sig):
            controls.append(dep / sig)
    tail = (
        (1 + np.sum(np.array(controls) >= a / se)) / (1 + len(controls))
        if np.isfinite(se)
        else np.nan
    )
    return {
        "tic": s.ID,
        "records": len(g),
        "usable": len(y),
        "inside": inside.sum(),
        "events": len(np.unique(n[inside])),
        "core_3sigma": central.sum(),
        "nearest_hr": min(abs(x)),
        "host_events_matched": (
            np.min(abs(reference[:, None] - t[None, :]), axis=1) < 2 / 1440
        ).sum(),
        "depth_ppm": a,
        "error_ppm": se,
        "injection_ppm": inj,
        "controls": len(controls),
        "tail": tail,
        "core_max_deficit_ppm": max(y[central], default=np.nan),
    }


def gaia_test(d):
    g = pd.read_parquet(raw / "g4_neighbors.parquet")
    assert set(g.source_id) == set(d.GAIA.iloc[:4].astype("int64"))
    t = btjd(g[g.source_id == int(d.GAIA[0])].g_obs_time, "TCB")
    ref = t[abs(phase(t, P, E)) < H / 2]
    return pd.DataFrame(
        [epochs(r, g[g.source_id == int(r.GAIA)], ref) for r in d.iloc[:4].itertuples()]
    )


if __name__ == "__main__":
    d = stars()
    gaia = gaia_test(d)
    print(gaia.round(3).to_string(index=False))
    gaia.to_csv("neighbor_epochs.csv", index=False, float_format="%.9g")
    all_rows = dilution(d)
    print(
        all_rows.groupby("tic")[["full_ppm", "stress_ppm"]]
        .max()
        .nlargest(6, "stress_ppm")
    )
    # Keep per-sector details for the three closest and for any other worst case.
    top = all_rows.loc[all_rows.groupby("sector").stress_ppm.idxmax(), "tic"]
    extreme = all_rows.groupby("tic")[["full_ppm", "stress_ppm"]].max()
    print("Other maximum", extreme.drop(d.ID[1:4]).max())
    assert extreme.drop(d.ID[1:4]).full_ppm.max() < 88
    assert len(extreme) == 31 and len(all_rows) == 155
    chosen = set(top) | set(d.ID[1:4])
    out = all_rows[all_rows.tic.isin(chosen)]
    out.to_csv("neighbor_response.csv", index=False, float_format="%.9g")
    print(out.round(3).to_string(index=False))
