"""Count effective independent visits and forecast power before interpreting velocities."""

import io

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.votable import parse_single_table
from astropy.time import Time
from extra669_ir import btjd
from ground import hip
from independent_flux import btjd as hiptime
from nirc2_gaia import BASE
from south48_inputs import FIELDS, aliases, fetch, raw
from toi669_inputs import CLOCK
from toi707_events import dt
from toi707_inputs import SIGNAL
from toi707_other import btime

PRED = {
    "hip": (lambda m: hiptime(m, "MJD"), hip["short"]),
    "t669": (btjd, CLOCK["c"]),
    "t707": (btime, SIGNAL),
}


def path(k):
    return raw / ("s48_" + k)


def screen():
    a = pd.read_csv(path("aasample"))

    def normal(names):
        return {s.replace(" ", "").replace("GL", "GJ") for s in names}

    assert len(a) == 203 and normal(a.id) == normal(aliases())
    catalog = SkyCoord(a.ra, a.dec, unit="deg")
    rows = []
    for key, (ra, dec) in FIELDS.items():
        dist = catalog.separation(SkyCoord(ra, dec, unit="deg")).deg
        g = pd.read_csv(path("gal" + key))
        assert len(g) < 120
        row = {
            "field": key,
            "nearest_aaps": a.iloc[dist.argmin()].id.replace(" ", ""),
            "gap_deg": dist.min(),
            "aaps_90as": sum(dist < 90 / 3600),
            "galah": len(g),
        }
        if key in PRED:
            l = pd.read_csv(path("lamcube" + key))
            row["lamost_60as"] = len(l)
            if key == "t669":
                assert l.obsid.item() == 432905021
        rows.append(row)
    pd.DataFrame(rows).to_csv("south48_stars.csv", index=False, float_format="%.10g")


def coverage():
    rows = []
    for key, (func, clock) in PRED.items():
        sky = parse_single_table(path("sky" + key)).to_table()
        d = pd.read_csv(path("nontess" + key))
        assert len(d) < 15000 and d.dataproduct_type.eq("image").all()

        def count(label, start, end, func=func, clock=clock, key=key):
            ok = np.isfinite(start + end)
            mid = (start[ok] + end[ok]) / 2
            gaps = abs(dt(func(mid), clock)) if len(mid) else np.array([])
            rows.append(
                {
                    "field": key,
                    "source": label,
                    "rows": len(ok),
                    "valid": len(mid),
                    "starts": len(np.unique(start[ok])),
                    "nearest_h": gaps.min() if len(gaps) else np.nan,
                    "inside": sum(gaps <= clock[2] / 2),
                    "possible_overlap": sum(
                        gaps <= clock[2] / 2 + 12 * (end[ok] - start[ok])
                    ),
                }
            )

        m = sky["mjd_obs"].astype(float).data
        count("SkyMapper", np.asarray(m), np.asarray(m + sky["exptime"] / 86400))
        for label, group in d.groupby("obs_collection"):
            count(label, group.t_min.values, group.t_max.values)
    pd.DataFrame(rows).to_csv("south48_images.csv", index=False, float_format="%.9g")


def rave(key):
    name = "raveid669" if key == "t669" else "ravet707"
    lines = [
        l for l in path(name).read_text().splitlines() if l and not l.startswith("#")
    ]
    assert lines[0].startswith(("recno", "_r"))
    return pd.read_csv(io.StringIO("\n".join(lines[:1] + lines[3:])), sep="\t")


def spectra():
    rows = []

    def add(key, survey, visit, mjd, velocity, error, n, ra, dec):
        func, clock = PRED[key]
        t = func(np.array([mjd]))[0]
        gap = dt(t, clock)
        offset = (
            SkyCoord(ra, dec, unit="deg")
            .separation(SkyCoord(*FIELDS[key], unit="deg"))
            .arcsec
        )
        rows.append(
            {
                "field": key,
                "survey": survey,
                "visit": visit,
                "offset_as": offset,
                "btjd": t,
                "gap_h": gap,
                "phase": gap / (24 * clock[0]) % 1,
                "rv_kms": velocity,
                "error_kms": error,
                "usable_pixels": n,
            }
        )

    for key in ("t669", "t707"):
        for _, r in rave(key).iterrows():
            obs = r.ObsID.strip()
            start, end = Time(
                [r["Obs.date"] + "T" + r["Obs." + k] for k in ("st", "end")],
                scale="utc",
            ).mjd
            assert 0 < end - start < 0.1
            with fits.open(path(obs + ".fits")) as hd:
                h = hd["SPECTRUM"].header
                y, e = hd["SPECTRUM"].data, hd["ERROR"].data
                use = np.isfinite(y + e) & (e > 0)
                w = h["CRVAL1"] + (np.arange(len(y)) + 1 - h["CRPIX1"]) * h["CDELT1"]
                # The published, normalized RAVE spectra have already been shifted.
                for ca in [8498.02, 8542.09, 8662.14]:
                    assert (
                        abs(w[np.nanargmin(np.where(abs(w - ca) < 5, y, np.nan))] - ca)
                        < 0.6
                    )
                add(
                    key,
                    "RAVE",
                    obs,
                    (start + end) / 2,
                    r.HRV,
                    r.e_HRV,
                    use.sum(),
                    r.RAJ2000,
                    r.DEJ2000,
                )
    with fits.open(path("lrs.fits.gz")) as hd:
        h = hd[0].header
        assert h["OBSID"] == 432905021 and h["NEXP"] == 3 and h["HELIO"]
        spec = hd[1].data[0]
        n = sum(np.isfinite(spec["FLUX"]) & (spec["IVAR"] > 0))
        add(
            "t669",
            "LAMOST",
            str(h["OBSID"]),
            Time(h["DATE-OBS"], scale="utc").mjd,
            h["Z"] * 299792.458,
            h["Z_ERR"] * 299792.458,
            n,
            h["RA"],
            h["DEC"],
        )
    g = pd.read_csv(path("galt707")).iloc[0]
    assert g.gaiadr3_source_id == 5280307324275126016 and g.flag_sp == 0
    times = []
    n = 0
    for band, line in zip("BVRI", [4861.32, 5688.2, 6562.8, 7771.94]):
        y, h = fits.getdata(path("Gal4" + band + ".fits"), header=True)
        assert h["BAND"] == band and int(h["OBJECT"]) == g.sobject_id
        times.append(h["TMID"])
        w = (
            h["CRVAL1"]
            + (np.arange(len(y)) + 1 - h["CRPIX1"]) * h["CDELT1"] * h["PC1_1"]
        )
        predicted = line * (1 + g.rv_comp_1 / 299792.458)
        assert (
            abs(
                w[np.nanargmin(np.where(abs(w - predicted) < 2, y, np.nan))] - predicted
            )
            < 0.55
        )
        n += np.isfinite(y).sum()
    assert np.ptp(times) * 86400 < 5 and abs(np.mean(times) - g.mjd) < 0.01
    add(
        "t707",
        "GALAH",
        str(g.sobject_id),
        np.mean(times),
        g.rv_comp_1,
        g.e_rv_comp_1,
        n,
        g.ra,
        g.dec,
    )
    s = pd.DataFrame(rows).sort_values(["field", "btjd"])
    s.to_csv("south48_visits.csv", index=False, float_format="%.13g")
    return s


def leverage(s):
    k = (
        pd.read_csv(BASE / "spec38_toi707.csv")
        .query("model=='both' and not equal_nights")
        .K_ms.item()
    )
    r = s[(s.survey == "RAVE") & (s.field == "t707")]
    phases = 2 * np.pi * r.phase.values
    unit = -np.sin(phases)
    sigma = 1000 * np.linalg.norm(r.error_kms)
    delta = np.diff(r.rv_kms).item() * 1000
    change = np.diff(unit).item()
    maxchange = abs(np.diff(np.exp(1j * phases)).item())
    return {
        "observed_ms": delta,
        "error_ms": sigma,
        "expected_ms": k * change,
        "max_ms": k * maxchange,
        "fitted_K_ms": delta / change,
        "sigma_K_ms": sigma / abs(change),
        "sigma_K_best_ms": sigma / maxchange,
    }


if __name__ == "__main__":
    fetch()
    screen()
    coverage()
    result = leverage(spectra())
    print(result)
    pd.DataFrame([result]).to_csv(
        "south48_velocity.csv", index=False, float_format="%.11g"
    )
