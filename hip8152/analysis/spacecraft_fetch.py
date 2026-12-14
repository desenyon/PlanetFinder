"""Fetch anonymous public image footprints, exposure maps and epoch photometry."""

import csv
import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from retrieve import raw, retrieve

ESA = "https://sky.esa.int/esasky-tap/tap/sync"
MAST = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
ESO = "https://archive.eso.org/tap_obs/sync"
SIA = "https://irsa.ipac.caltech.edu/SIA"
ANNEX = "https://vizier.cfa.harvard.edu/ftp/cats/I/239/epophot/"
FIELDS = {
    "ir_esa": "mv_spitzer_irac_fdw",
    "jw_esa": "mv_v_jwst_obs_fdw",
    "jw_img": "mv_v_v_esasky_jwst_images_fdw_fdw",
    "jw_spec": "mv_v_v_esasky_jwst_spectra_fdw_fdw",
    "hst_img": "mv_v_v_hst_mmi_observation_fdw_fdw",
}
BOX = "s_ra between 25.8 and 26.6 and s_dec between -18.8 and -18"


def fetch(item):
    name, (url, params) = item
    assert name == Path(name).name
    p = raw / name
    if not p.exists():
        with requests.get(url, params=params, timeout=120, auth=lambda r: r) as r:
            r.raise_for_status()
            if not r.content or b"<html" in r.content[:300].lower():
                raise ValueError(name)
            p.write_bytes(r.content)


def get(q):
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, q.items()))


def tap(url, q):
    return url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}


def invoke(service, params, size=5000):
    req = {
        "service": "Mast." + service,
        "params": params,
        "format": "json",
        "pagesize": size,
        "page": 1,
    }
    return "https://mast.stsci.edu/api/v0/invoke", {"request": json.dumps(req)}


def guide(a, b):
    filters = [
        {"paramName": key, "values": [{"min": pos - 0.1, "max": pos + 0.1}]}
        for pos, key in [(a, "gs_ra"), (b, "gs_dec")]
    ]
    return invoke("Jwst.Filtered.GuideStar", {"columns": "*", "filters": filters}, 100)


def mast(name):
    r = json.loads((raw / name).read_bytes())
    assert r["status"] == "COMPLETE"
    if name != "jwcontrol":
        assert r["paging"]["rowsFiltered"] == len(r["data"])
    return r["data"]


def galex():
    ids = {str(x["obsid"]) for x in mast("mastr") if x["obs_collection"] == "GALEX"}
    assert ids == {"29526", "29528"}
    get({"g" + k: invoke("Caom.Products", {"obsid": k}) for k in ids})
    q = {}
    for k in ids:
        for r in mast("g" + k):
            f = r["productFilename"]
            if "00-visits" in r["dataURI"] and f.endswith(
                ("nd-exp.fits.gz", "fd-exp.fits.gz")
            ):
                src = (
                    "https://mast.stsci.edu/api/v0.1/Download/file",
                    {"uri": r["dataURI"]},
                )
                assert q.setdefault(f, src) == src
    return q


def interval(name, k, key):
    path = raw / (k + "_data")
    if path.exists():
        return
    lines = (raw / k).read_text().splitlines()
    nums = [s.split("=") for s in lines if "=" in s and not s.startswith(("#", "%"))]
    idx = [v[0] for v in nums].index(key)
    left, right = [int(s[1]) - 1 for s in nums[idx : idx + 2]]
    with requests.get(
        ANNEX + name,
        headers={"Range": f"bytes={left}-{right - 1}"},
        timeout=120,
        auth=lambda r: r,
    ) as r:
        r.raise_for_status()
        data = r.content
        if r.status_code == 200:
            data = data[left:right]
        assert len(data) == right - left
        path.write_bytes(gzip.decompress(data))


def download():
    raw.mkdir(exist_ok=True)
    with open("followup.tsv") as f:
        retrieve(
            next(x for x in csv.DictReader(f, delimiter="\t") if x["file"] == "neo.tbl")
        )
    get(
        {
            "sha": (
                SIA,
                {
                    "POS": "CIRCLE 26.2092 -18.40145 0.01",
                    "COLLECTION": "spitzer_sha",
                    "MAXREC": 4000,
                },
            ),
            "shahot": (
                SIA,
                {
                    "POS": "CIRCLE 330.7949 18.8843 0.002",
                    "COLLECTION": "spitzer_sha",
                    "MAXREC": 4000,
                },
            ),
            "irall": (SIA, {"POS": "CIRCLE 26.2092 -18.40145 0.002", "MAXREC": 40000}),
            "mastr": invoke(
                "Caom.Cone", {"ra": 26.2092, "dec": -18.40145, "radius": 0.003}
            ),
            "jwfull": guide(26.2092, -18.40145),
            "jwcontrol": guide(80.434, -69.498),
            "nearir": tap(
                ESA,
                "select top 300 obs_id,ra_deg,dec_deg,start_time_mjd,end_time_mjd,instrument from observations.mv_spitzer_irac_fdw where "
                + BOX.replace("s_ra", "ra_deg").replace("s_dec", "dec_deg"),
            ),
            "nearjw": tap(
                ESA,
                "select top 300 obs_id,s_ra,s_dec,t_min,t_max,instrument_name from observations.mv_v_jwst_obs_fdw where "
                + BOX,
            ),
            "hip3": (
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                {"-source": "I/239", "HIP": 8152, "-out.max": 20},
            ),
            "ReadMe": (ANNEX + "ReadMe", {}),
            "hep.gz.idx": (ANNEX + "hep.gz.idx", {}),
            "tycidx": (ANNEX + "tep58/5855.gz.idx", {}),
            "ngtscover": tap(
                ESO,
                "select top 200 * from ivoa.obscore where 1=contains(point('ICRS',26.2092,-18.40145),s_region) and obs_collection='NGTS'",
            ),
            "ngtswide": tap(
                ESO,
                "select top 200 * from ivoa.obscore where s_ra between 23.2 and 29.2 and s_dec between -21.4 and -15.4 and obs_collection='NGTS'",
            ),
            "csa": tap(
                ESO,
                "select top 1000 obs_collection,instrument_name,dp_id,s_ra,s_dec,t_min,t_max,t_exptime,dataproduct_type from ivoa.obscore where "
                + BOX,
            ),
        }
        | {
            k: tap(
                ESA,
                f"select top 100 * from observations.{v} where 1=intersects(circle('ICRS',26.2092,-18.40145,0.003),fov)",
            )
            for k, v in FIELDS.items()
        }
        | {
            k: tap(
                MAST,
                "select count(*) as n from ivoa.obscore where "
                + BOX
                + f" and obs_collection='{v}'",
            )
            for k, v in [("masth", "HST"), ("mastj", "JWST")]
        }
        | {
            f"cat{n}": tap(
                "https://archive.eso.org/tap_cat/sync",
                f"select top 100 SOURCE_ID,RA_NGTS,DEC_NGTS,NGTS_MAG,NPTS from safcat.{name} where RA_NGTS between 26.18 and 26.24 and DEC_NGTS between -18.43 and -18.37",
            )
            for n, name in enumerate(
                ["NGTS_SOURCE_CATALOGUE_fits_V1", "NGTS_SOURCE_CAT_V2"]
            )
        }
    )
    get(galex())
    interval("hep.gz", "hep.gz.idx", "008152")
    interval("tep58/5855.gz", "tycidx", "2286-1")


if __name__ == "__main__":
    download()
