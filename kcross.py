"""Cross-match additional NASA pipeline generations and literature identifiers."""

from concurrent.futures import ThreadPoolExecutor

import requests

from kcatalog import D


def tap(sql):
    r = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params={"query": sql, "format": "csv"},
        timeout=55,
    )
    r.raise_for_status()
    return r


def cross(tab):
    try:
        stem = "tce" if "tce" in tab else "koi"
        r = tap(
            f"select kepid,{stem}_period,{stem}_time0bk,{stem}_duration from {tab} where kepid in (5289854,10130039,9412623,11769689,5866724,8242434,11259686)"
        )
        print(tab, r.text[:185], flush=True)
        (D / f"{tab}.csv").write_bytes(r.content)
    except Exception as e:
        print(str(e)[:128], flush=True)


if __name__ == "__main__":
    tables = tap("select table_name from TAP_SCHEMA.tables").text.lower()
    print(tables[:540])
    with ThreadPoolExecutor(3) as pool:
        list(
            pool.map(
                cross,
                [
                    x.strip('"')
                    for x in tables.splitlines()
                    if x.strip('"').endswith(("_tce", "_koi"))
                ],
            )
        )
