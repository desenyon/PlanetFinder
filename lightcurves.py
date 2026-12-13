"""Retrieve public two-minute SPOC photometry by TESS Input Catalog ID."""

import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

LC = Path("data/lc")
LC.mkdir(exist_ok=True)


def search(ids):
    query = {
        "service": "Mast.Caom.Filtered",
        "params": {
            "columns": "obs_id,sequence_number",
            "filters": [
                {"paramName": "obs_collection", "values": ["TESS"]},
                {"paramName": "target_name", "values": list(map(str, ids))},
            ],
        },
        "format": "json",
        "pagesize": 20000,
        "page": 1,
    }
    for _ in range(4):
        resp = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(query)},
            timeout=90,
        ).json()
        if resp["status"] == "COMPLETE":
            assert resp["paging"]["pagesFiltered"] <= 1
            return sorted(
                {row["obs_id"] for row in resp["data"] if row["obs_id"].endswith("-s")}
            )
    raise RuntimeError(resp.get("msg"))


def get(obs):
    _, s, tic, _, _ = obs.split("-")
    path = LC / f"{int(tic)}-{int(s[1:])}.fits"
    if path.exists():
        return
    directory = "/".join(re.findall("....", tic))
    url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{s}/{directory}/{obs}_lc.fits"
    for _ in range(3):
        try:
            r = requests.get(url, timeout=45)
            r.raise_for_status()
            with fits.HDUList.fromstring(r.content) as h:
                assert h[0].header["TICID"] == int(tic)
                assert h[1].data["PDCSAP_FLUX"].size > 100
            path.write_bytes(r.content)
            return
        except (
            requests.RequestException,
            OSError,
            ValueError,
            KeyError,
            AssertionError,
        ) as err:
            msg = str(err)
    print(obs, msg, flush=True)


def fetch(ids, cap=10):
    obs = search(ids)
    chosen = []
    for i in ids:
        names = [o for o in obs if f"-{i:016d}-" in o]
        chosen.extend(names[-cap:])
        print(i, len(names), [o.split("-")[1] for o in names[-cap:]], flush=True)
    with ThreadPoolExecutor(7) as pool:
        list(pool.map(get, chosen))


if __name__ == "__main__":
    fetch([int(i) for i in sys.argv[1:]])
