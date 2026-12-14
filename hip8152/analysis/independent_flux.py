"""Test the fixed TESS ephemeris against independent optical and IR photometry."""

from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.table import Table
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.utils import iers
from ground import hip, phase

iers.conf.auto_download = False
star = SkyCoord(26.2093, -18.4014, unit="deg")
P, E, H = hip["short"]
raw = Path("raw")


def gaia(kind):
    d = pd.read_parquet(next(raw.glob("g4_" + kind + "_*.parquet")))
    assert d.source_id.eq(5140454049422547200).all()
    return d


def btjd(values, clock):
    v = np.asarray(values, dtype=float)
    if clock == "TCB":
        return Time(2455197.5, v, format="jd", scale="tcb").tdb.jd - 2457000
    # Geocentric timing approximation for WISE and ground data.
    t = Time(
        v,
        format="jd" if clock == "HJD" else "mjd",
        scale="utc",
        location=EarthLocation.from_geocentric(0, 0, 0, unit="m"),
    )
    b = t.tdb + t.light_travel_time(star)
    if clock == "HJD":
        b -= t.light_travel_time(star, kind="heliocentric")
    return b.jd - 2457000


def asas():
    rows = []
    for line in (raw / "asas3").read_text().splitlines():
        if line.startswith("#dataset="):
            field = line.split(";")[0].split("=")[1].strip()
        if line.startswith("#desig="):
            target = line.split("=")[1].strip()
        if line.startswith("#") or not line.strip():
            continue
        x = line.split()
        if target == "014450-1824.1" and x[11] in ("A", "B") and float(x[1]) < 29:
            rows.append([float(x[0]) + 2450000, float(x[1]), float(x[6]), field])
    return pd.DataFrame(rows, columns=["hjd", "mag", "err", "field"])


def profile(label, t, f, err, group=None, mags=False):
    f = np.array(f, float)
    err = np.array(err, float)
    if mags:
        f = 10 ** (-0.4 * f)
        err *= 0.4 * np.log(10) * f
    d = pd.DataFrame(dict(t=t, f=f, e=err, g=0 if group is None else np.asarray(group)))
    d = d[np.isfinite(d.t + d.f + d.e) & (d.e > 0) & (d.f > 0)].copy()
    d["cycle"] = np.rint((d.t - E) / P).astype(int)
    d["x"] = phase(d.t, P, E)
    d["inside"] = abs(d.x) < H / 2
    hits = d[d.inside]
    for planet in ["b", "c"]:
        p, e, h = hip[planet]
        d = d[abs(phase(d.t, p, e)) > h / 2 + 0.25]
    # Separate zero points. A group with no off-transit baseline cannot test a dip.
    d = d[d.groupby("g").inside.transform("nunique") == 2].copy()
    row = dict(
        survey=label,
        visits=len(t),
        hits=len(hits),
        usable=int(d.inside.sum()),
        events=d[d.inside].cycle.nunique(),
    )
    if len(d) <= d.g.nunique() + 1:
        return row
    med = d.groupby("g").f.transform("median")
    y = (d.f / med - 1).to_numpy() * 1e6
    sig = (d.e / med).to_numpy() * 1e6
    design = pd.get_dummies(d.g, dtype=float).to_numpy()
    shape = np.clip(0.5 + (0.5 * H - abs(d.x.to_numpy())) / (0.16 * H), 0, 1)
    X = np.column_stack([-shape, design])
    cov = np.linalg.inv((X.T / sig**2) @ X)
    beta = cov @ (X.T @ (y / sig**2))
    resid = y - X @ beta
    scale = max(1.0, np.sqrt(np.sum((resid / sig) ** 2) / (len(y) - len(beta))))
    row.update(
        depth_ppm=beta[0], error_ppm=np.sqrt(cov[0, 0]) * scale, scatter_factor=scale
    )
    return row


def run():
    a = gaia("phot")
    rows = []
    for k in ["g", "bp", "rp"]:
        ok = np.isfinite(a[k + "_flux"] + a[k + "_flux_error"] + a[k + "_obs_time"]) & (
            a[k + "_flux_error"] > 0
        )
        if k == "g":
            ok &= a.g_n_obs >= 5
        b = a[ok]
        t = btjd(b[k + "_obs_time"], "TCB")
        rows.append(
            profile("Gaia " + k.upper(), t, b[k + "_flux"], b[k + "_flux_error"])
        )
        if k == "g":
            inwin = abs(phase(t, P, E)) < H / 2
            c = gaia("ccd")
            c = c[c.transit_id.isin(b[inwin].transit_id)]
            print("Gaia G in-window minutes", phase(t[inwin], P, E) * 60)
            print("Per-CCD records matching these same visits", len(c))
            print(
                "Per-CCD usable counts",
                [np.sum(np.isfinite(x) & (x > 0)) for x in c.af_flux],
            )
            clean = (np.stack(b.phot_ccd_proc_flags)[:, 1:10] == 0).all(axis=1)
            rows.append(
                profile(
                    "Gaia G all AF flags zero",
                    t[clean],
                    b.loc[clean, "g_flux"],
                    b.loc[clean, "g_flux_error"],
                )
            )
    d = asas()
    rows.append(profile("ASAS-3", btjd(d.hjd, "HJD"), d.mag, d.err, d.field, True))
    for neo in [False, True]:
        a = (
            Table.read(raw / "neo.tbl", format="ascii.ipac").to_pandas()
            if neo
            else pd.read_csv(raw / "allwise_p3as_mep", dtype={"cc_flags": str})
        )
        for j in range(2):
            k = f"w{j + 1}"
            suffix = "" if neo else "_ep"
            m = k + "mpro" + suffix
            err = k + "sigmpro" + suffix
            ok = (
                (a.cc_flags.str[j] == "0")
                & (a.qi_fact > 0)
                & np.isfinite(a[m] + a[err])
                & (a[err] > 0)
            )
            if neo:
                ok &= (a.qual_frame > 0) & (a.ph_qual.str[j] == "A")
            b = a[ok].sort_values("mjd")
            t = btjd(b.mjd, "MJD")
            group = np.cumsum(np.diff(t, prepend=t[0]) > 10)
            rows.append(
                profile(
                    ("NEOWISE " if neo else "AllWISE ") + k.upper(),
                    t,
                    b[m],
                    b[err],
                    group,
                    True,
                )
            )
    df = pd.DataFrame(rows)
    print(df.round(2).to_string(index=False))
    df.to_csv("independent_flux.csv", index=False, float_format="%.5f")


if __name__ == "__main__":
    run()
