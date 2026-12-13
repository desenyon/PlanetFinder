"""Fetch the machine-readable SPOC validation report for LP 792-16."""

import json
from pathlib import Path

import requests


def query(service, params):
    q = dict(service=service, params=params, format="json", pagesize=5000, page=1)
    for _ in range(4):
        r = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(q)},
            timeout=80,
        )
        r.raise_for_status()
        a = r.json()
        if a["status"] == "COMPLETE":
            return a["data"]
    raise ValueError(a.get("msg"))


if __name__ == "__main__":
    obs = query(
        "Mast.Caom.Filtered",
        {
            "columns": "obsid,obs_id,obs_collection",
            "filters": [{"paramName": "target_name", "values": ["437259912"]}],
        },
    )
    print(obs, flush=True)
    for o in obs:
        if "s0001-s0096" not in o["obs_id"]:
            continue
        product = query("Mast.Caom.Products", {"obsid": str(o["obsid"])})
        print([a["productFilename"] for a in product], flush=True)
        for a in product:
            if a["productFilename"].endswith("dvr.xml"):
                resp = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file",
                    params={"uri": a["dataURI"]},
                    timeout=90,
                )
                resp.raise_for_status()
                Path("data", a["productFilename"]).write_bytes(resp.content)
