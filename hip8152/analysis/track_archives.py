"""Anonymous spectra and footprint checks. Save no temporary download URLs to Git."""

import csv
import hashlib
import json

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from followup_fetch import gaia_group
from independent_flux import E, H, P, btjd, phase, star
from spacecraft_fetch import get, raw, tap

LCO = "https://archive-api.lco.global/frames/"
DC = "https://datacentral.org.au/vo/tap/sync"
CADC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
SOURCE = 5140454049422547200
MID = 10717770


def inputs():
    raw.mkdir(exist_ok=True)
    for filename in ["gaia_groups.tsv", "epoch_spectra.tsv"]:
        with open(filename) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["product"] in ["rv", "rvs"]:
                    gaia_group(row)
    query = "select top 5 ra,dec,gaiadr3_source_id from galah_dr4.mainspectable"
    get(
        {
            "gal18ctl": tap(DC, query),
            "gal18id": tap(DC, query + f" where gaiadr3_source_id={SOURCE}"),
            "galah18c": tap(
                DC,
                "select top 10 * from galah_dr4.mainspectable where ra between 26.196 and 26.222 and dec between -18.415 and -18.387",
            ),
            "cadc18": tap(
                CADC,
                "select top 200 obs_id,obs_collection,instrument_name,t_min,t_max,dataproduct_type from ivoa.obscore where obs_collection <> 'TESS' and 1=contains(point('ICRS',26.2093,-18.4014),s_region)",
            ),
            "lcoarea": (
                LCO,
                {
                    "covers": "POINT(26.2093 -18.4014)",
                    "limit": 100,
                    "reduction_level": 91,
                },
            ),
            "lcoid": (
                LCO,
                {"request_id": 1715820, "reduction_level": 91, "limit": 100},
            ),
        }
    )


def catalog():
    path = raw / "lco38.fits.fz"
    if not path.exists():
        response = requests.get(LCO + str(MID) + "/", auth=lambda r: r, timeout=90)
        response.raise_for_status()
        row = response.json()
        assert row["id"] == MID and row["request_id"] == 1715820
        f = requests.get(row["version_set"][0]["url"], auth=lambda r: r, timeout=90)
        if not f.ok:
            raise ValueError("Public LCO download failed. Refresh frame metadata.")
        path.write_bytes(f.content)
    assert (
        hashlib.md5(path.read_bytes()).hexdigest() == "035d53b568aea3e299ba1f3cb6b4c0c5"
    )
    with fits.open(path) as f:
        h = f["SCI"].header
        assert h["OBJECT"] == "TIC164767175.02" and h["FILTER"] == "ip"
        cat = f["CAT"].data
        dist = star.separation(SkyCoord(cat["ra"], cat["dec"], unit="deg")).arcsec
        i = dist.argmin()
        assert i == cat["flux"].argmax() and dist[i] < 2 and cat["flag"][i] == 0
        print(
            "LCO target",
            h["DATE-OBS"],
            "offset (arcsec)",
            dist[i],
            "peak / saturation",
            cat["peak"][i] / h["SATURATE"],
            "formal ppm",
            1e6 * cat["fluxerr"][i] / cat["flux"][i],
        )


def coverage():
    assert len(pd.read_csv(raw / "gal18ctl")) == 5
    for name in ["gal18id", "galah18c"]:
        d = pd.read_csv(raw / name)
        assert "gaiadr3_source_id" in d and d.empty
    visits = []

    def record(label, t, exposure):
        dt = phase(t, P, E)
        hits = abs(dt) < H / 2 + exposure / 7200
        visits.append(
            {
                "source": label,
                "visits": len(t),
                "first_btjd": t.min(),
                "last_btjd": t.max(),
                "closest_hr": dt[np.argmin(abs(dt))],
                "overlaps": hits.sum(),
            }
        )

    lco = []
    for name in ["lcoarea", "lcoid"]:
        page = json.loads((raw / name).read_text())
        assert page["next"] is None
        obs = pd.DataFrame(page["results"]).sort_values("observation_date")
        lco.append(obs)
    d = lco[0]
    assert list(d.id) == list(lco[1].id) and d.id.is_unique and MID in d.id.values
    assert (
        d.target_name.eq("TIC164767175.02").all()
        and d.primary_optical_element.eq("ip").all()
    )
    ex = d.exposure_time.to_numpy()
    mid = (
        Time(
            d.observation_date.str.rstrip("Z").tolist(), format="isot", scale="utc"
        ).mjd
        + ex / 172800
    )
    record("LCO Tenerife i", btjd(mid, "MJD"), ex)
    d = pd.read_csv(raw / "cadc18")
    assert len(d) < 200
    for name in ["CFHT", "SDSS", "GEMINI"]:
        obs = (
            d[d.obs_collection == name]
            .drop_duplicates(["obs_id", "t_min"])
            .sort_values("t_min")
        )
        t = (obs.t_min + obs.t_max).to_numpy() / 2
        record(
            "CADC " + name, btjd(t, "MJD"), (obs.t_max - obs.t_min).to_numpy() * 86400
        )
    visits = pd.DataFrame(visits)
    print(visits.to_string(index=False))
    visits.to_csv("track_coverage.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    inputs()
    catalog()
    coverage()
