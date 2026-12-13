import re
from concurrent.futures import ThreadPoolExecutor

import requests

from kgather import D, base


def sc(k):
    name = f"{k:09d}"
    root = f"kepler/public/lightcurves/{name[:4]}/{name}/"
    r = requests.get(
        base, params={"list-type": 2, "prefix": root, "max-keys": 500}, timeout=25
    )
    names = re.findall(r"<Key>([^<]+_slc.fits)</Key>", r.text)
    print("SC", len(names), names[:2], flush=True)
    (D / f"{k}_sc.txt").write_text("\n".join(names))

    def one(s):
        path = D / "lc" / s.split("/")[-1]
        if path.exists():
            return
        r = requests.get(base + s, timeout=75)
        r.raise_for_status()
        path.write_bytes(r.content)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, names))


def prior(source, url, params):
    r = requests.get(url, params=params, timeout=45)
    print(source, r.status_code, len(r.content), r.text[:90], flush=True)
    if r.ok:
        (D / f"{source}.json").write_bytes(r.content)
        if source == "z":
            print(
                [
                    (x["id"], x["metadata"]["title"][:115])
                    for x in r.json()["hits"]["hits"][:15]
                ],
                flush=True,
            )


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        a = pool.submit(sc, 10130039)
        b = pool.submit(
            prior,
            "z",
            "https://zenodo.org/api/records",
            {
                "q": '"Kepler-334" OR "10130039" OR "KOI-1909" OR "K01909.04"',
                "size": 25,
            },
        )
        c = pool.submit(
            prior,
            "oa",
            "https://api.openalex.org/works",
            {
                "search": '"Kepler-334" AND "planet"',
                "per_page": 50,
                "select": "title,doi,publication_year",
            },
        )
        for p in (a, b, c):
            p.result()
