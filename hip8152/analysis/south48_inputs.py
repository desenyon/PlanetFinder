"""Anonymous public southern survey inputs. AAT raw timeouts are distinct from AAPS coverage."""

import csv
import hashlib
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits
from spacecraft_fetch import get, tap
from toi669_inputs import check, raw

HERE = Path(__file__).resolve().parent
FIELDS = {
    "hip": (26.2093, -18.4014),
    "t669": (158.90066, -5.18168),
    "t707": (98.729583, -67.537275),
    "tau": (26.017, -15.9375),
    "mu": (266.036, -51.834),
}
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SIM = "https://simbad.harvard.edu/simbad/sim-tap/sync"


def aat_search(key):
    """Optional live rerun. Keep incomplete searches separate from empty catalogs."""
    a, b = FIELDS[key]
    r = requests.post(
        "https://archives.datacentral.org.au/api/query/",
        json={"ra": a, "dec": b, "radius": 90},
        timeout=120,
        auth=lambda req: req,
    )
    r.raise_for_status()
    r.json()
    (raw / ("s48_aat_" + key + ".json")).write_bytes(r.content)


def aliases():
    with (raw / "s48_sensitivity").open() as f:
        for _ in range(18):
            next(f)
        names = sorted({line[:8].strip() for line in f})
    assert len(names) == 203
    return [re.sub("([A-Z]+)([0-9])", r"\1 \2", n) for n in names]


def queries():
    ids = ",".join("'" + s + "'" for s in aliases())
    q = {
        "aasample": tap(
            SIM,
            "select top 1000 main_id,ra,dec,id from basic join ident on oid=oidref where id in ("
            + ids
            + ")",
        ),
        "raveid669": (
            VIZ,
            {
                "-source": "III/283/ravedr6",
                "ID": "J103536.2-051054",
                "-out.all": 1,
                "-out.max": 30,
            },
        ),
        "ravet707": (
            VIZ,
            {
                "-source": "III/283/ravedr6",
                "-c": "98.729583 -67.537275",
                "-c.rs": 60,
                "-out.all": 1,
                "-out.max": 150,
            },
        ),
    }
    for k, (a, b) in FIELDS.items():
        q["gal" + k] = tap(
            "https://datacentral.org.au/vo/tap/sync",
            f"select top 120 * from galah_dr4.mainspectable where ra between {a - 0.035} and {a + 0.035} and dec between {b - 0.025} and {b + 0.025}",
        )
        if k in ("tau", "mu"):
            continue
        q["lamcube" + k] = (
            "https://www.lamost.org/dr12/v2.0/table/combined/q",
            {
                "pos.type": "cone",
                "pos.racenter": a,
                "pos.deccenter": b,
                "pos.radius": 60,
                "output.fmt": "csv",
                "showcol": [
                    "combined.obsid",
                    "combined.obsdate",
                    "combined.mjd",
                    "combined.ra",
                    "combined.dec",
                    "combined.designation",
                    "combined.planid",
                    "combined.spid",
                    "combined.fiberid",
                ],
            },
        )
        q["sky" + k] = (
            "https://api.skymapper.nci.org.au/public/siap/dr4/query",
            {"POS": f"{a},{b}", "SIZE": 0.02, "FORMAT": "image/fits"},
        )
        q["nontess" + k] = tap(
            "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
            f"select top 15000 obs_collection, instrument_name, t_min, t_max, t_exptime, obs_id, obs_publisher_did, dataproduct_type, target_name, s_ra, s_dec, calib_level from ivoa.obscore where 1=contains(point('ICRS',{a},{b}),s_region) and obs_collection!='TESS'",
        )
    return {"s48_" + k: v for k, v in q.items()}


def galah_digest(p):
    with fits.open(p) as hd:
        assert len(hd) == 1 and hd[0].verify_checksum() == hd[0].verify_datasum() == 1
        # Data Central generates a new timestamp and checksums for every delivery.
        header = b"".join(
            c.image.encode("ascii")
            for c in hd[0].header.cards
            if c.keyword not in ("CHECKSUM", "DATASUM")
            and not c.image.startswith("HISTORY This file was generated at")
        )
        return hashlib.sha256(header + hd[0].data.tobytes()).hexdigest()


def product(row):
    if row["digest"] == "sha256":
        return check(row)
    assert row["digest"] == "galah"
    get({row["file"]: (row["url"], {})})
    if galah_digest(raw / row["file"]) != row["sha256"]:
        raise ValueError(row["file"])


def fetch():
    raw.mkdir(exist_ok=True)
    with (HERE / "south48.tsv").open() as f, ThreadPoolExecutor(3) as pool:
        list(pool.map(product, csv.DictReader(f, delimiter="\t")))
    get(queries())


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    for k in ("tau", "hip", "t669", "t707", "mu"):
        try:
            aat_search(k)
            print(k, "review returned response")
        except (requests.RequestException, ValueError) as error:
            print(k, "unavailable", type(error).__name__)
