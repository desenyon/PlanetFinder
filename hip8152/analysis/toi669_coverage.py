"""Account for anonymous LCO, PEST, ESO and Keck observations, plus Gemini contrast."""

import json
from io import StringIO

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation
from astropy.time import Time
from ground import phase
from spacecraft_fetch import get, tap
from toi669_feros import TARGET
from toi669_inputs import E, P, raw
from toi669_rv import data


def btjd(utc):
    t = Time(
        utc, scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m")
    )
    return t.tdb.jd - 2457000 + t.light_travel_time(TARGET).value


def frames():
    rows = []
    # LCO returned count=1 and next=null on a full 100-row page. Keep
    # incrementing offset until a short page, checking frame IDs for repeats.
    for i in range(0, 10000, 100):
        key = f"lco669_{i}" if i else "leadlco"
        params = {
            "covers": "POINT(158.90066 -5.18168)",
            "limit": 100,
            "reduction_level": 91,
        }
        if i:
            params["offset"] = i
        get({key: ("https://archive-api.lco.global/frames/", params)})
        page = json.loads((raw / key).read_text())["results"]
        rows.extend(page)
        if len(page) < 100:
            break
    else:
        raise ValueError("check LCO pagination")
    d = pd.DataFrame(rows)
    assert d.id.is_unique and d.reduction_level.eq(91).all()
    mid = (
        pd.to_datetime(d.observation_date, utc=True, format="mixed")
        .dt.tz_convert(None)
        .to_numpy()
        + pd.to_timedelta(d.exposure_time / 2, unit="s").to_numpy()
    )
    d["dt"] = phase(btjd(mid), P, E)
    d["match"] = d.target_name.str.contains("124573851")
    d["distance_hr"] = abs(d.dt) - d.exposure_time / 7200
    return d.groupby(["match", "observation_day"], as_index=False).agg(
        images=("id", "size"), nearest_hours=("distance_hr", "min")
    )


def crosscheck():
    get(
        {
            "kh669": tap(
                "https://koa.ipac.caltech.edu/TAP/sync",
                "select top 500 koaid,targname,ra,dec,iodin,exptime from koa_hires where ra between 158.8 and 159.0 and dec between -5.3 and -5.0",
            ),
            "obs669": tap(
                "https://archive.eso.org/tap_obs/sync",
                "select top 80 * from ivoa.obscore where instrument_name='FEROS' and (target_name like '%TOI%669%' or (s_ra between 158.84 and 158.95 and s_dec between -5.24 and -5.12))",
            ),
        }
    )
    assert set(pd.read_csv(raw / "obs669").dp_id + ".fits") == set(
        pd.read_csv("toi669_feros.csv").id
    )
    d = pd.read_csv(raw / "kh669").query("iodin=='T' and targname=='T000669'")
    time = pd.to_datetime(
        d.koaid.str.slice(3, 11), format="%Y%m%d", utc=True
    ) + pd.to_timedelta(d.koaid.str.slice(12, 17).astype(int), unit="s")
    t = pd.to_datetime(data().Date, format="mixed")
    delta = (
        abs(time.astype("int64").to_numpy()[:, None] - t.astype("int64").to_numpy())
        / 1.0e9
    )
    assert np.all(delta.min(axis=0) <= 10) and len(set(delta.argmin(axis=0))) == 62
    print(
        "Iodine images without a published velocity:",
        d.loc[delta.min(axis=1) > 10, "koaid"].tolist(),
    )
    # ExoFOP tables sharing the LCO dates do not add independent nights.
    for key, col in [("ex60046", "BJD_TDB"), ("ex205219", "JD_UTC")]:
        x = pd.read_csv(raw / key, sep="\t")[col].to_numpy()
        t = (
            x - 2457000
            if col == "BJD_TDB"
            else btjd(Time(x, format="jd", scale="utc").datetime64)
        )
        print(key, len(t), min(abs(phase(t, P, E))))
        assert min(abs(phase(t, P, E))) > 10
    assert "20210227" in (raw / "ex203537").read_text()
    pest = np.loadtxt(raw / "ex58728", usecols=0) - 2457000
    assert min(abs(phase(pest, P, E))) > 19
    print("PEST", len(pest), min(abs(phase(pest, P, E))))


def contrast():
    depths = pd.read_csv("toi669_transits.csv")
    depth = (
        depths.query(
            "label=='c' and sample=='isolated' and series=='corrected'"
        ).depth.item()
        * 1.0e-6
    )
    # A fully eclipsed contaminant alone gives d = f / (1+f).
    rows = []
    for key, color in [("ex75612", 832), ("ex75613", 562)]:
        s = (raw / key).read_text()
        assert "TOI669" in s
        radius, dm = np.loadtxt(
            StringIO(s.split("# fit of angular separation vs. relative mag. limit:")[1])
        ).T
        for r in [0.1, 0.2, 0.5, 0.7, 1.0]:
            rows.append(
                {
                    "band_nm": color,
                    "radius_arcsec": r,
                    "contrast_mag": np.interp(r, radius, dm),
                    "equal_color_total_eclipse_mag": -2.5
                    * np.log10(depth / (1 - depth)),
                }
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    crosscheck()
    for name, frame in [("contrast", contrast()), ("lco", frames())]:
        frame.to_csv("toi669_" + name + ".csv", index=False, float_format="%.10g")
        print(frame.round(4).to_string(index=False))
