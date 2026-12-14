"""Public survey queries, TESS response files and matched Gaia DR4 epoch data."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor

import requests
from followup_fetch import gaia_group
from retrieve import raw, retrieve
from spacecraft_fetch import get, tap

NASA = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
WASP = "https://wasp.cerit-sc.cz/search"
TARGET = (26.2096, -18.4009)
CONTROL = (240.446272, -36.309683)
CATALOGS = {
    "v0": "J/PASP/132/K4202",
    "v1": "J/PASP/131/G5001",
    "v2": "J/PASP/131/H4201",
    "v4": "J/ApJ/881/9",
    "v5": "J/ApJ/902/115",
    "v6": "J/AJ/156/241",
    "v7": "B/vsx/vsx",
    "v8": "I/358/veb",
    "v10": "J/AJ/155/39",
    "vasas": "II/366/catv2021",
    "vtess": "J/ApJS/258/16/tess-ebs",
}


def viz(cat, r, limit=300):
    return "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", {
        "-source": cat,
        "-c": "26.2096 -18.4009",
        "-c.rs": r,
        "-out.add": "_r",
        "-out.max": limit,
    }


def queries():
    q = {}
    for label, coords, r in [
        ("h", TARGET, 0.02),
        ("w", TARGET, 1),
        ("c", CONTROL, 0.01),
    ]:
        a, b = coords
        key = {"h": "wasphip", "w": "waspwide", "c": "waspctl"}[label]
        q[key] = (
            WASP,
            {
                "ra": a,
                "dec": b,
                "radius": r,
                "radiusUnit": "deg",
                "limit": 50,
                "ptsmin": 1,
            },
        )
        for survey in ["superwasp", "kelt"]:
            a, b = (
                (314.25401, 23.67482) if survey == "kelt" and label == "c" else coords
            )
            q[("w" if survey == "superwasp" else "k") + label] = tap(
                NASA,
                f"select top 100 * from {survey}timeseries where ra between {a - r:.5f} and {a + r:.5f} and dec between {b - r:.5f} and {b + r:.5f}",
            )
    q.update({k: viz(c, 180) for k, c in CATALOGS.items()})
    q.update(
        {
            "wide" + k[1:]: viz(CATALOGS[k], 3600, 10)
            for k in ["v6", "v7", "v8", "vasas"]
        }
    )
    q["evryt"] = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": "J/AJ/162/147", "-out.max": 100},
    )
    q["ticwide"] = viz("IV/39/tic82", 90)
    q["gaiawide"] = viz("I/355/gaiadr3", 90)
    q["vespa.zip"] = (
        "https://www.superwasp.org/media/exports/c98/c980d2bb353a45bba2ec9cfeb44c63fd/superwasp-vespa-export.zip",
        {},
    )
    return q


def products():
    files = []
    for name in ["sources", "followup"]:
        with open(name + ".tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                path = r["file"]
                if (
                    path == "hiptic"
                    or path.endswith("_tp.fits")
                    and path.startswith("hip_")
                    or "-prf-" in path
                ):
                    files.append(r)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(retrieve, files))
    d = sorted(
        json.loads((raw / "hiptic").read_bytes())["data"], key=lambda x: x["dstArcSec"]
    )
    ids = [int(r["GAIA"]) for r in d[:4]]
    with open("gaia_groups.tsv") as f:
        row = next(
            r for r in csv.DictReader(f, delimiter="\t") if r["product"] == "phot"
        )
    gaia_group(row, field_ids=ids)


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    products()
    q = queries()
    # CERIT publishes an HTML result page. Validate its object links separately.
    for key in ["wasphip", "waspwide", "waspctl"]:
        url, params = q.pop(key)
        path = raw / key
        if not path.exists():
            r = requests.get(url, params=params, timeout=90, auth=lambda req: req)
            r.raise_for_status()
            assert b"SuperWASP - found objects" in r.content
            path.write_bytes(r.content)
    get(q)
