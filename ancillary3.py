"""Additional archival epochs, Gaia cone searches and prior reports for individual survivors."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests
from astropy.io import fits

from gather3 import D, R, fetch
from hunt3 import plan
from qlp import fetch as qlp_fetch


def context(tic):
    h = fits.getheader(next(D.glob(f"{tic}-*.fits")))
    x, y = h["RA_OBJ"], h["DEC_OBJ"]

    def save(filename, url, params=None):
        path = D / f"{tic}-{filename}"
        if not path.exists():
            r = requests.get(url, params=params, timeout=50)
            r.raise_for_status()
            path.write_bytes(r.content)
        return path

    q = f"""SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,parallax,pmra,pmdec,ruwe,non_single_star,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.025)) ORDER BY phot_g_mean_mag"""
    a = save(
        "sectors.json",
        "https://mast.stsci.edu/tesscut/api/v0.1/sector",
        {"ra": x, "dec": y},
    )
    done = set(plan().query("tic==@tic").s)
    sectors = {int(i["sector"]) for i in json.loads(a.read_text())["results"]}
    print(tic, "extra sectors", sorted(sectors - done), flush=True)
    avail = pd.read_csv(R / "available.csv").query("tic==@tic")
    for row in avail.itertuples():
        if row.s not in done:
            fetch(row)
    for s in sorted(sectors - set(avail.s)):
        qlp_fetch((tic, s))
    try:
        save(
            "gaia.csv",
            "https://gea.esac.esa.int/tap-server/tap/sync",
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        )
    except requests.RequestException as exc:
        print(tic, "Gaia unavailable", str(exc)[:45])
    save("exofop.html", "https://exofop.ipac.caltech.edu/tess/target.php", {"id": tic})
    toi = int(pd.read_csv(R / "priority.csv").set_index("TIC ID").loc[tic].TOI)
    z = save(
        "zenodo.json",
        "https://zenodo.org/api/records",
        {"q": f'"{tic}" OR "TOI-{toi}"', "size": 25},
    )
    print(
        tic,
        [
            (i["id"], i["metadata"]["title"][:60])
            for i in json.loads(z.read_text())["hits"]["hits"]
        ][:6],
        flush=True,
    )


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        futures = [pool.submit(context, int(i)) for i in sys.argv[1:]]
        for f in futures:
            if f.exception():
                print(f.exception())
