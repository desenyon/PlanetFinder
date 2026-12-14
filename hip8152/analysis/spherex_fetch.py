"""IRSA SPHEREx DR1/QR3 target-plane inventory, detector maps and small cutouts."""

import hashlib
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from independent_flux import E, H, P, btjd, hip, phase, raw

IRSA = "https://irsa.ipac.caltech.edu/"
BUCKET = "https://nasa-irsa-spherex.s3.amazonaws.com/"
POINT = "point('ICRS',26.2092,-18.40145)"
QUERIES = {
    "splist2": "select top 5000 p.obs_publisher_did,p.time_bounds_lower,p.time_bounds_upper,a.uri from spherex.plane as p join spherex.artifact as a on a.planeid=p.planeid where 1=contains("
    + POINT
    + ",p.poly) and a.producttype='science'",
    "spfilters": "select top 5000 obs_id,obs_collection,t_min,energy_bandpassname,obs_publisher_did,obs_title,obs_release_date,access_url from spherex.obscore where 1=contains("
    + POINT
    + ",s_region)",
}
MAPS = {
    "spectral_wcs": "cal-swcs-v5-2026-191",
    "solid_angle_pixel_map": "cal-sapm-v3-2026-191",
}
DIGEST = "4a8749bdf8817ce36632beabbf28737620f83a5977733decbf029cbd194fb17b"


def get(path, url, params=None, refresh=False):
    if path.exists() and not refresh:
        return
    for i in range(3):
        try:
            r = requests.get(url, params=params, auth=lambda x: x, timeout=100)
            r.raise_for_status()
            if path.suffix == ".fits":
                if not (r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0):
                    raise ValueError(path)
            elif b"obs_publisher_did" not in r.content.splitlines()[0]:
                raise ValueError(path)
            tmp = path.with_suffix(".part")
            tmp.write_bytes(r.content)
            tmp.replace(path)
            return
        except (requests.RequestException, ValueError):
            if i == 2:
                raise
            time.sleep(2**i)


def catalog(refresh=False):
    raw.mkdir(exist_ok=True)
    for file, q in QUERIES.items():
        get(
            raw / file,
            IRSA + "TAP/sync",
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
            refresh,
        )
    a, b = [pd.read_csv(raw / file) for file in QUERIES]
    assert max(len(a), len(b)) < 5000
    b = b[b.obs_collection.isin(["spherex_dr1", "spherex_qr3"]) & (b.t_min < 61233)]
    d = a.merge(b, on="obs_publisher_did", validate="one_to_one")
    assert len(d) == len(b) and np.allclose(
        d.time_bounds_lower, d.t_min, rtol=0, atol=1e-6
    )
    digest = hashlib.sha256("\n".join(sorted(d.obs_publisher_did)).encode()).hexdigest()
    if digest != DIGEST:
        raise ValueError(f"Archive selection changed, review {digest}")
    d["band"] = d.obs_publisher_did.str[-1].astype(int)
    assert d.energy_bandpassname.eq("SPHEREx-D" + d.band.astype(str)).all()
    assert not d.duplicated(["obs_id", "band"]).any()
    d["mjd"] = (d.time_bounds_lower + d.time_bounds_upper) / 2
    t = btjd(d.mjd, "MJD")
    d["dt"] = phase(t, P, E)
    d["epoch"] = np.rint((t - E) / P).astype(int)
    d["other"] = False
    for p, e, h in [hip["b"], hip["c"]]:
        d["other"] |= abs(phase(t, p, e)) <= h / 2 + 0.25
    d["hit"] = abs(d.dt) <= H / 2
    d["date"] = np.floor(d.mjd).astype(int)
    return d.sort_values(["mjd", "band"])


def selected(d):
    return d[d.band.isin(d[d.hit].band)]


def map_key(name, band):
    tag = MAPS[name]
    return f"{name}/{tag}/{band}/{name}_D{band}_spx_{tag}.fits"


def frame(uri):
    assert uri.startswith("ibe/data/spherex/") and uri.endswith(".fits")
    get(
        raw / uri.split("/")[-1],
        IRSA + uri,
        {"center": "26.2092,-18.40145", "size": 0.06},
    )


def fetch(refresh=False):
    d = catalog(refresh)
    print(
        len(d),
        "planes",
        d.obs_id.nunique(),
        "observations",
        sum(d.hit),
        "in-window planes",
    )
    planes = selected(d)
    for band in planes.band.unique():
        for key in MAPS:
            item = map_key(key, band)
            get(raw / item.split("/")[-1], BUCKET + "dr1/" + item)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(frame, planes.uri))


if __name__ == "__main__":
    import sys

    fetch("--refresh" in sys.argv)
