"""Check a single archival systemic velocity. Catalog velocities in km/s."""

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel
from astropy.time import Time
from independent_flux import E, P, gaia, phase, star
from legacy_epochs import clock

from rave_fetch import FIELD, OBS, raw


def table(file, name):
    text = (raw / file).read_text()
    assert "Error=" not in text
    data = text.split("#Name: " + name + "\n")[1].split("#Table")[0]
    lines = [r for r in data.splitlines() if r and not r.startswith("#")]
    if not lines:
        return pd.DataFrame()
    out = pd.DataFrame(
        [[i.strip() for i in r.split("\t")] for r in lines[3:]],
        columns=lines[0].split("\t"),
    )
    return out


def identity():
    d = table("cat283", "III/283/ravedr6")
    r = d.iloc[0]
    assert len(d) == 1 and r.ObsID == OBS and r.Nrep == "1" and float(r["_r"]) < 0.3
    assert float(r.Plate) == 1 and r.Field == FIELD and r.P == "n"
    g = table("cat283", "III/283/xgaiae3")
    assert g.ObsID.tolist() == [OBS] and int(g.Gaiae3.iloc[0]) == 5140454049422547200
    assert table("rvsp", "III/283/spectra").ObsID.tolist() == [OBS]
    versions = [
        table("cat272", "III/272/ravedr4"),
        table("cat279", "III/279/rave_dr5"),
        table("cat279", "III/279/rave_on"),
    ]
    for df in versions:
        assert df.Name.tolist() == [OBS] and df.RAVE.tolist() == [r.ID]
    for file in ["cat284", "cat286"]:
        s = (raw / file).read_text()
        assert (
            "#Column\t_r" in s
            and "Error=" not in s
            and not any(a.strip() and a.strip()[0].isdigit() for a in s.splitlines())
        )
    return r, versions


def timing(r, dr5):
    site = EarthLocation.from_geodetic(149.0661, -31.2733, 1165)
    ends = Time(
        [r["Obs.date"] + "T" + r[k] for k in ["Obs.st", "Obs.end"]],
        location=site,
        scale="utc",
    )
    span = (ends[1] - ends[0]).sec
    assert 0 < float(r.Exp) <= span
    assert ends[0].mjd < float(dr5.MJDOBS.iloc[0]) < ends[1].mjd
    t = ends[0] + 0.5 * (ends[1] - ends[0])
    b = (t.tdb + t.light_travel_time(star)).jd - 2457000
    n = round((b - E) / P)
    v = np.array([1, n])
    uncertainty = np.sqrt(v @ clock() @ v)
    # Observatory calibration papers use barycentric language, while the
    # catalog says heliocentric. Bound the effect, do not correct it twice.
    sun = get_body_barycentric_posvel("sun", t)[1].xyz.to_value("km/s")
    frame = abs(sun @ star.cartesian.xyz.value)
    return {
        "btjd": b,
        "span_s": span,
        "exposure_s": float(r.Exp),
        "phase_hr": phase(b, P, E),
        "sigma_min": uncertainty,
        "sun_projection_kms": frame,
        "d_mps": -0.802719 * np.sin(2 * np.pi * (b - E) / P),
    }


def plate():
    a = table("plate", "III/283/ravedr6")
    g = table("plate2", "III/283/xgaia2")
    assert len(a) == len(g) == 64 and a.Field.eq(FIELD).all() and a.Plate.nunique() == 1
    joined = a.merge(g, on="ObsID", suffixes=("_r", "_g"), validate="one_to_one")
    assert len(joined) == len(a)
    for k in ["HRV_r", "HRV_g", "R", "e_HRV_r", "e_HRV_g", "cHRV", "Nrv"]:
        joined[k] = pd.to_numeric(joined[k], errors="coerce")
    d = joined[
        (joined.P == "n")
        & (joined.R > 10)
        & (abs(joined.cHRV) < 10)
        & (joined.e_HRV_r > 0)
        & (joined.e_HRV_r < 3)
        & (joined.e_HRV_g > 0)
        & (joined.e_HRV_g < 3)
        & (joined.Nrv >= 3)
    ].copy()
    t = d[d.ObsID == OBS].iloc[0]
    assert int(t.Gaia) == 5140454049422547200
    q = d[d.ObsID != OBS]
    assert len(q) >= 10 and q.Gaia.is_unique
    diff = (q.HRV_r - q.HRV_g).to_numpy()
    offset = np.median(diff)
    mad = 1.4826 * np.median(abs(diff - offset))
    # Common zero point uncertainty from a star bootstrap. Use at least
    # the measured field scatter for the individual velocity difference.
    sim = np.random.default_rng(8152).choice(diff, (10000, len(diff)))
    zerr = np.std(np.median(sim, axis=1), ddof=1)
    dr2diff = t.HRV_r - t.HRV_g
    sigma = np.hypot(max(np.hypot(t.e_HRV_g, t.e_HRV_r), mad), zerr)
    b = gaia("rv")
    assert b.rv_validity_flag.all() and b.transit_id.is_unique
    modern = np.median(b.radial_velocity)
    return {
        "stars": len(q),
        "zero_kms": offset,
        "zero_error_kms": zerr,
        "mad_kms": mad,
        "gaia2_kms": t.HRV_g,
        "gaia2_err_kms": t.e_HRV_g,
        "raw_difference_kms": dr2diff,
        "adjusted_kms": dr2diff - offset,
        "scale_kms": sigma,
        "three_scale_kms": 3 * sigma,
        "gaia4_visits": len(b),
        "gaia4_median_kms": modern,
        "diff4_kms": t.HRV_r - modern,
    }


def result():
    r, versions = identity()
    return (
        {
            "observation": OBS,
            "date": r["Obs.date"],
            "rave_kms": float(r.HRV),
            "err_kms": float(r.e_HRV),
            "rave_dr4": float(versions[0].HRV.iloc[0]),
            "rave_dr5": float(versions[1].HRV.iloc[0]),
            "snr": float(r["S/N"]),
            "correlation": float(r.R),
            "zero_applied": float(r.cHRV),
        }
        | timing(r, versions[1])
        | plate()
    )


if __name__ == "__main__":
    d = pd.DataFrame([result()])
    print(d.T.to_string())
    d.to_csv("rave_velocity.csv", index=False, float_format="%.11g")
