"""Obtain catalog context, observing sectors and follow-up images for selected TIC IDs."""

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

from fields import get


def fetch(tic):
    h = fits.getheader(next(Path("data/lc").glob(f"{tic}-*.fits")))
    x, y = h["RA_OBJ"], h["DEC_OBJ"]
    q = f"""SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,parallax,pmra,pmdec,ruwe,non_single_star,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.025)) ORDER BY phot_g_mean_mag"""
    gaia = (
        requests.Request(
            "GET",
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        )
        .prepare()
        .url
    )
    for url, label in [
        (
            f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={x}&dec={y}",
            "sectors.json",
        ),
        (gaia, "gaia.csv"),
        (f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}", "exofop.html"),
        (f"https://tessebs.villanova.edu/{tic:010d}", "eb.html"),
    ]:
        try:
            get((url, Path(f"data/{tic}-{label}")))
        except requests.RequestException as exc:
            print(exc, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(fetch, map(int, sys.argv[1:])))
