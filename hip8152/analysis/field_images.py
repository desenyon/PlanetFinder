"""Timing and pixel quality of survey images near HIP 8152."""

import warnings

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation
from astropy.io import fits
from astropy.io.votable import parse_single_table
from astropy.time import Time
from astropy.wcs import WCS
from field_history import history, projected
from field_motion import location, origin
from independent_flux import btjd, hip, phase, star
from retrieve import raw

P, E, H = hip["short"]


def surveys():
    for name, times in [
        ("PS1", pd.read_csv(raw / "ps1", sep=r"\s+").mjd),
        ("SkyMapper", parse_single_table(raw / "skymapper").to_table()["mjd_obs"]),
        ("ESO", pd.read_csv(raw / "eso").t_min),
    ]:
        dt = phase(btjd(np.array(times, dtype=float), "MJD"), P, E)
        yield {
            "survey": name,
            "records": len(times),
            "near": (abs(dt) <= H / 2 + 0.5).sum(),
            "nearest_hours": abs(dt).min(),
        }


def exposures():
    ps = pd.read_csv(raw / "ps1", sep=r"\s+")
    cat = pd.read_csv(raw / "ps_cat")
    s = origin()
    site = EarthLocation.from_geodetic(-156.257, 20.708, 3055)
    for k, row in ps[ps["filter"].isin(["y", "z"])].iterrows():
        a, h = fits.getdata(raw / f"w{k}.fits", header=True)
        mask = fits.getdata(raw / f"m{k}.fits")
        assert (
            a.shape == mask.shape == (300, 300) and row["filter"] == h["FPA.FILTER"][0]
        )
        assert h["TIMESYS"] == "TAI"
        mid = h["MJD-OBS"] + h["EXPTIME"] / 172800
        t = Time(mid, format="mjd", scale="tai", location=site)
        bjd = (t.tdb + t.light_travel_time(star)).jd - 2457000
        offset = phase(bjd, P, E)
        if any(
            abs(phase(bjd, p, e)) < d / 2 + 0.25 for p, e, d in [hip["b"], hip["c"]]
        ):
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            w = WCS(h)
        x, y = projected(w, t)
        yy, xx = np.indices(a.shape)
        r = (
            np.hypot(xx - x, yy - y)
            * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
            * 3600
        )
        core = r <= 1.0
        finite = np.isfinite(a)
        flags = np.nan_to_num(mask).astype(int)
        saturated = (flags & 32) != 0
        # Retain finite pixels without bits 0 through 6 for a diagnostic
        # of halo stability. Pixels near a bright star can carry other flags.
        ok = finite & ((flags & 127) == 0)
        wing = (r >= 4) & (r <= 7)
        sky = (r >= 20) & (r <= 30)
        fraction = (ok & wing).sum() / wing.sum()
        value = np.nan
        if fraction >= 0.5 and (sky & ok).sum() > 500:
            value = (
                (np.median(a[ok & wing]) - np.median(a[sky & ok]))
                * 10 ** (-0.4 * (h["FPA.ZP"] - 23))
                / h["EXPTIME"]
            )
        east, north = location(t)
        dr = (cat.ra - s.ra) * np.cos(np.deg2rad(s.dec)) * 3600 - east * 0.001
        dd = (cat.dec - s.dec) * 3600 - north * 0.001
        match = cat[(abs(cat.obsTime - mid) * 86400 < 1) & (np.hypot(dr, dd) < 1.5)]
        yield {
            "index": k,
            "band": row["filter"],
            "epoch": round((bjd - E) / P),
            "hours": offset,
            "exp": h["EXPTIME"],
            "near": abs(offset) <= H / 2 + 0.5,
            "inside": abs(offset) <= H / 2,
            "blank": not finite.any(),
            "core_finite": finite[core].mean(),
            "sat_mask": saturated[core].mean(),
            "matches": len(match),
            "satstar": ((match.infoFlag & 128) != 0).sum(),
            "wing_good": fraction,
            "wing": value,
        }


def diagnostic(d):
    for band, part in d.groupby("band"):
        valid = part[(part.wing > 0) & (part.exp == 30)]
        ref = valid[~valid.near].wing
        hits = valid[valid.inside].wing
        yield {
            "band": band,
            "usable_wings": len(valid),
            "out_count": len(ref),
            "in_count": len(hits),
            "out_scatter_ppm": 1e6 * np.std(ref, ddof=1) / np.mean(ref),
            "in_out_ratio": hits.mean() / ref.mean(),
        }


if __name__ == "__main__":
    visits = pd.DataFrame(exposures())
    for name, data in [
        ("surveys", pd.DataFrame(surveys())),
        ("windows", visits[visits.near].drop(columns=["index", "wing", "near"])),
        ("wings", pd.DataFrame(diagnostic(visits))),
        ("history", pd.DataFrame(history())),
    ]:
        print(data.round(4).to_string(index=False))
        data.to_csv("field_" + name + ".csv", index=False, float_format="%.9g")
