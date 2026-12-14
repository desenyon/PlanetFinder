"""Public WISE, LCO, SOAR, TIC and CHIRON checks at the three fixed clocks."""

import csv
import hashlib
import json
import re
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.utils import iers
from legacy_survey import BASE
from spacecraft_fetch import get
from survey_inputs import VIZ
from toi669_inputs import check, raw, shape
from toi707_events import dt, mask
from toi707_gaia import CENTER
from toi707_inputs import CLOCK, LEVEL, TIC
from toi707_pixels import HOST, near

iers.conf.auto_download = False
ORIGIN = EarthLocation.from_geocentric(0, 0, 0, unit="m")
LCO = "https://archive-api.lco.global/frames/"


def verify(row):
    if row["file"] not in ("t707allwise_p3as_mep", "t707neo.tbl"):
        check(row)
        return
    # TAP does not guarantee row order. Hash every record after sorting,
    # retaining the header separately, all columns and all duplicate rows.
    path = raw / row["file"]
    if not path.exists():
        response = requests.get(row["url"], auth=lambda request: request, timeout=120)
        response.raise_for_status()
        path.write_bytes(response.content)
    lines = path.read_bytes().splitlines()
    if path.name == "t707neo.tbl":
        # IPAC repeats the query timestamp and a temporary status URL.
        lines = [
            v for v in lines if not v.startswith((b"\\DATETIME=", b"\\StatusFile "))
        ]
        head = [v for v in lines if v.startswith((b"\\", b"|"))]
        rows = lines[len(head) :]
    else:
        head, rows = lines[:1], lines[1:]
    content = b"\n".join([*head, *sorted(rows)]) + b"\n"
    if hashlib.sha256(content).hexdigest() != row["sha256"]:
        raise ValueError(path.name + " measurements changed")


def inputs():
    raw.mkdir(exist_ok=True)
    with (
        Path(__file__).resolve().with_name("toi707_extra.tsv").open() as f,
        ThreadPoolExecutor(3) as pool,
    ):
        list(pool.map(verify, csv.DictReader(f, delimiter="\t")))
    get(
        {
            "t707": (
                VIZ,
                {
                    "-source": "IV/39/tic82",
                    "-c": "98.729583 -67.537275",
                    "-c.rs": 150,
                    "-out": "TIC,RAJ2000,DEJ2000,Tmag,GAIA",
                    "-out.max": 1000,
                },
            ),
            "lcorequest_id": (LCO, {"request_id": 3704138, "limit": 100}),
            "lcocovers": (LCO, {"covers": "POINT(98.72958 -67.537275)", "limit": 100}),
        }
    )


def btime(mjd):
    t = Time(np.asarray(mjd), scale="utc", format="mjd", location=ORIGIN)
    return t.tdb.jd - 2457000 + t.light_travel_time(CENTER).value


def infrared():
    output = []
    for survey, suf in [("NEOWISE", ""), ("AllWISE", "_ep")]:
        d = (
            Table.read(raw / "t707neo.tbl", format="ascii.ipac").to_pandas()
            if not suf
            else pd.read_csv(raw / "t707allwise_p3as_mep", dtype={"cc_flags": str})
        )
        assert len(d) < 3000
        dist = SkyCoord(d.ra, d.dec, unit="deg").separation(CENTER).arcsec
        d["t"] = btime(d.mjd)
        for i, band in enumerate(["w1", "w2"]):
            val = band + "mpro" + suf
            err = band + "sigmpro" + suf
            good = (
                (dist < 1)
                & (d.cc_flags.str[i] == "0")
                & (d.qi_fact > 0)
                & (d[err] > 0)
                & np.isfinite(d[val] + d[err])
            )
            if not suf:
                good &= (d.qual_frame > 0) & (d.ph_qual.str[i] == "A")
            a = d[good].sort_values("t")
            assert a.mjd.is_unique
            for name, clock in CLOCK.items():
                data = a.loc[mask(a.t, name)]
                t = data.t.to_numpy()
                h = dt(t, clock)
                z = shape(t, clock)
                p, e, _ = clock
                event = np.rint((t - e) / p)
                med = np.median(data[val])
                f = 10 ** (-0.4 * (data[val].to_numpy() - med))
                y = (1 - f) * 1e6
                # Convert quoted magnitude errors at the typical out-of-event flux.
                sigma = data[err].to_numpy() * 1e6 * np.log(10) / 2.5
                w = sigma**-2
                groups = np.cumsum(np.diff(t, prepend=t[0]) > 10)

                def center(v, weights=w, ids=groups):
                    return (
                        v
                        - (np.bincount(ids, v * weights) / np.bincount(ids, weights))[
                            ids
                        ]
                    )

                x = center(z)
                hit = z > 0
                row = {
                    "survey": survey,
                    "band": band,
                    "body": name,
                    "records": len(d),
                    "usable": len(t),
                    "inside": sum(hit),
                    "events": len(np.unique(event[hit])),
                    "nearest_h": h[np.argmin(abs(h))],
                    "groups": groups.max() + 1,
                    "median_mag": med,
                }
                info = np.sum(x * x * w)
                if info > 1e-18:
                    op = x * w / info
                    v = center(y)
                    depth = op @ v
                    residual = v - x * depth
                    # Floor the residual scatter estimate at the quoted error and keep whole event errors together.
                    scale = max(
                        1, np.sqrt((w @ residual**2) / (len(v) - row["groups"] - 1))
                    )
                    block = pd.Series(op * residual).groupby(event).sum()
                    n = row["events"]
                    empirical = (
                        np.linalg.norm(block) * np.sqrt(n / (n - 1)) if n > 1 else 0
                    )
                    unc = max(scale / np.sqrt(info), empirical)
                    row.update(
                        depth_ppm=depth,
                        sigma_ppm=unc,
                        formal_ppm=info**-0.5,
                        cluster_ppm=empirical if n > 1 else np.nan,
                        injection_ppm=op @ center(y + LEVEL[name] * z) - depth,
                        negative_ppm=op @ center(y - LEVEL[name] * z) - depth,
                    )
                output.append(row)
    return pd.DataFrame(output)


def soar():
    image = fits.getdata(raw / "x31329.fits")
    assert image.shape == (200, 200) and np.isfinite(image).all()
    # Extract the three line segments of the public contrast curve, not the ACF inset or individual markers.
    source = (raw / "x31654.pdf").read_bytes()
    page = zlib.decompress(source.split(b"stream\n", 1)[1].split(b"endstream", 1)[0])
    xticks = np.array(
        re.findall(rb"([\d.]+) 43.73125 m\n[\d.]+ 47.23125 l", page), float
    )
    yticks = np.array(
        re.findall(rb"40.60625 ([\d.]+) m\n44.10625 [\d.]+ l", page), float
    )
    assert len(xticks) == 7 and len(yticks) == 8
    # Labels on the pinned plot run from 0 to 3 arcsec and 0 to 7 magnitudes.
    paths = re.findall(
        rb"1.5 w \[ \] 0 d 0\nG /DeviceRGB cs\n([\d.]+) ([\d.]+) m\n([\d.]+) ([\d.]+) l",
        page,
    )
    assert len(paths) == 3
    x, y = np.unique(np.array(paths, float).reshape(-1, 2), axis=0).T
    sep = (x - xticks[0]) / np.mean(np.diff(xticks)) * 0.5
    mag = (y - yticks[0]) / np.mean(np.diff(yticks))
    np.testing.assert_allclose(sep, [0.05, 0.2, 0.3, 3.149], atol=0.002)
    grid = np.array([0.05, 0.1, 0.2, 0.25, 0.3, 0.5, 1, 2, 3])
    contrast = np.interp(grid, sep, mag)
    target = 248e-6
    flux = 10 ** (-0.4 * contrast)
    return pd.DataFrame(
        {
            "arcsec": grid,
            "delta_I": contrast,
            "flux_ppm": 1e6 * flux / (1 + flux),
            "limit_full": -2.5 * np.log10(target / (1 - target)),
            "limit_half": -2.5 * np.log10(target / (0.5 - target)),
        }
    )


def blends():
    f = near().reset_index()
    # TIC identifiers refer to DR2. Match by position, including the moving target.
    t = (
        pd.read_csv(raw / "t707", comment="#", sep="\t", skiprows=None, dtype=str)
        .iloc[2:]
        .copy()
    )
    assert len(t) < 1000
    stars = SkyCoord(t.RAJ2000.astype(float), t.DEJ2000.astype(float), unit="deg")
    idx, sep, _ = SkyCoord(f.ra, f.dec, unit="deg").match_to_catalog_sky(stars)
    f["match_as"] = sep.arcsec
    f["tic"] = t.TIC.astype(int).to_numpy()[idx]
    f["Tmag"] = pd.to_numeric(t.Tmag, errors="coerce").to_numpy()[idx]
    f = f[f.match_as < 0.7].copy()
    assert f.tic.is_unique and f.loc[0, "tic"] == TIC and f.loc[0, "source_id"] == HOST
    flux = 10 ** (-0.4 * (f.Tmag - f.loc[0, "Tmag"]))
    f["fraction_ppm"] = 1e6 * flux / flux.sum()
    fit = pd.read_csv(BASE / "toi707_position.csv").query(
        "body=='candidate' and mode=='pointing' and sample=='all'"
    )
    f = f.merge(fit, left_on="source_id", right_on="source", validate="one_to_one")
    f["eclipse_equal"] = 248 / f.fraction_ppm
    f["eclipse_prf"] = f.model_depth / f.fraction_ppm
    return f[
        [
            "source_id",
            "tic",
            "sep",
            "match_as",
            "Tmag",
            "fraction_ppm",
            "eclipse_equal",
            "model_depth",
            "eclipse_prf",
            "host_advantage",
        ]
    ]


def ground():
    by_request = json.loads((raw / "lcorequest_id").read_bytes())
    by_sky = json.loads((raw / "lcocovers").read_bytes())
    assert not by_request["next"] and not by_sky["next"]
    d = pd.DataFrame(by_request["results"] + by_sky["results"]).drop_duplicates("id")
    d = d[(d.reduction_level == 91) & (d.configuration_type == "EXPOSE")].copy()
    assert d.target_name.str.contains(str(TIC)).all() and d.observation_date.is_unique
    mjd = (
        Time(d.observation_date.str.rstrip("Z").tolist(), scale="utc").mjd
        + d.exposure_time.to_numpy() / 172800
    )
    chiron = []
    for key in [1040966, 1040967, 1040996, 1040997]:
        h = fits.getheader(raw / f"x{key}.fits")
        assert str(TIC) in h["OBJECT"] and h["IODCELL"] == "OUT"
        chiron.append(Time(h["DATE-OBS"], scale="utc").mjd + h["EXPTIME"] / 172800)
    out = []
    for label, t in [("LCO", btime(mjd)), ("CHIRON", btime(chiron))]:
        for name, clock in CLOCK.items():
            h = dt(t, clock)
            out.append(
                {
                    "instrument": label,
                    "body": name,
                    "frames": len(t),
                    "nights": len(set(np.floor(t))),
                    "start": min(t),
                    "end": max(t),
                    "nearest_h": h[np.argmin(abs(h))],
                    "inside": sum(abs(h) < clock[2] / 2),
                }
            )
    return pd.DataFrame(out)


if __name__ == "__main__":
    inputs()
    for name, fn in [
        ("infrared", infrared),
        ("soar", soar),
        ("blends", blends),
        ("ground", ground),
    ]:
        tab = fn()
        tab.to_csv(f"toi707_{name}.csv", index=False, float_format="%.12g")
        print(
            tab.query("body=='candidate'").round(3).to_string(index=False)
            if "body" in tab
            else tab.head(4).round(3).to_string(index=False)
        )
