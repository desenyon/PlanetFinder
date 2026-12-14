"""Get public Gaia DR4, Pan-STARRS DR2, SkyMapper, ESO, DSS and 2MASS inputs."""

import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from followup_fetch import gaia_group
from retrieve import raw


def adql(url, q):
    return url, {"LANG": "ADQL", "REQUEST": "doQuery", "FORMAT": "csv", "QUERY": q}


def listings():
    coord = {"ra": 26.2092, "dec": -18.40145}
    ps = "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py"
    products = {
        "field": adql(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            "select source_id,ref_epoch,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',26.20920,-18.40145,0.01))",
        ),
        "ps1": (ps, dict(**coord, filters="grizy", type="warp")),
        "psmask": (ps, dict(**coord, filters="zy", type="warp.mask")),
        "ps_cat": (
            "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
            dict(**coord, radius=0.0025),
        ),
        "skymapper": (
            "https://api.skymapper.nci.org.au/public/siap/dr4/query",
            {"POS": "26.2092,-18.40145", "SIZE": 0.022, "FORMAT": "image/fits"},
        ),
        "eso": adql(
            "https://archive.eso.org/tap_obs/sync",
            "select top 1000 obs_collection,instrument_name,obs_id,t_min,em_min,t_exptime,access_url from ivoa.obscore where 1=contains(point('ICRS',26.2092,-18.40145),s_region) and dataproduct_type='image'",
        ),
    }
    for name, v in [
        ("dss", "poss1_red"),
        ("dss2", "poss1_blue"),
        ("dss3", "poss2ukstu_blue"),
    ]:
        products[name] = (
            "https://archive.stsci.edu/cgi-bin/dss_search",
            {
                "v": v,
                "r": "26.2092",
                "d": "-18.40145",
                "e": "J2000",
                "h": "5",
                "w": "5",
                "f": "fits",
                "c": "none",
            },
        )
    for k in [21, 33]:
        for b in "JHK":
            products["mass" + b + str(k)] = (
                f"https://irsa.ipac.caltech.edu/cgi-bin/2MASS/IM/nph-im?ds=asky&atdir=/ti02&dh=980810s&scan=122&name={b.lower()}i12200{k}.fits",
                {},
            )
    return products


def warps():
    p = pd.read_csv(raw / "ps1", sep=r"\s+")
    m = pd.read_csv(raw / "psmask", sep=r"\s+")
    out = {}
    for i, row in p[p["filter"].isin(["z", "y"])].iterrows():
        mask = m[(m["filter"] == row["filter"]) & (abs(m.mjd - row.mjd) < 1e-7)]
        for prefix, source in [("w", row.filename), ("m", mask.filename.item())]:
            out[f"{prefix}{i}.fits"] = (
                "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
                {
                    "ra": 26.2092,
                    "dec": -18.40145,
                    "size": 300,
                    "format": "fits",
                    "red": source,
                },
            )
    return out


def fetch(item):
    name, (url, params) = item
    path = raw / name
    if not path.exists():
        with requests.get(url, params=params, auth=lambda r: r, timeout=120) as r:
            r.raise_for_status()
            path.write_bytes(r.content)


def digest(name):
    # Cutout generation dates change. Hash pixels in fixed precision and order.
    a = fits.getdata(raw / name).astype("<f4")
    a[np.isnan(a)] = np.nan
    return sha256(a.tobytes()).hexdigest()


def main():
    raw.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, listings().items()))
        list(pool.map(fetch, warps().items()))
    with open("field_pixels.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if digest(row["file"]) != row["sha256"]:
                raise ValueError("Pixel data changed: " + row["file"])
    with open("scan_groups.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["product"] in ("ast", "img"):
                gaia_group(row)


if __name__ == "__main__":
    main()
