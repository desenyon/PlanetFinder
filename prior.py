"""Search public Zenodo metadata for additional mentions by TIC and alternate ID."""

import json

import requests

from expand import R


def run():
    for tic, alias in [
        (437259912, "LP 792-16"),
        (306990399, "TOI-5034"),
        (317597583, "TOI-1630"),
        (298070500, "TOI-5395"),
        (359271092, "GJ 341"),
        (63898957, "TOI-261"),
    ]:
        r = requests.get(
            "https://zenodo.org/api/records",
            params={"q": f'"{tic}" OR "{alias}"', "size": 25},
            timeout=30,
        )
        print(tic, r.status_code, flush=True)
        if not r.ok:
            continue
        hits = r.json()["hits"]
        rows = [
            dict(
                id=a["id"],
                title=a["metadata"]["title"],
                description=a["metadata"].get("description", ""),
            )
            for a in hits["hits"]
        ]
        (R / f"{tic}_zenodo.json").write_text(json.dumps(rows, indent=1))
        for a in rows[:8]:
            print(a["id"], a["title"][:120], flush=True)


if __name__ == "__main__":
    run()
