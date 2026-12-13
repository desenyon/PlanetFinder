import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from astropy.io import fits

from fields import get


def download(tic):
    h = fits.getheader(next(Path("data/lc").glob(f"{tic}-*.fits")))
    ra, dec = h["RA_OBJ"], h["DEC_OBJ"]
    sectorlist = json.loads(Path(f"data/{tic}-sectors.json").read_text())["results"]
    jobs = []
    for f in sectorlist:
        sector = int(f["sector"])
        if not Path(f"data/lc/{tic}-{sector}.fits").exists():
            url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&x=11&y=11&units=px&sector={sector}"
            jobs.append((url, Path(f"data/{tic}-s{sector}.zip")))
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(get, jobs))


if __name__ == "__main__":
    import sys

    for tic in sys.argv[1:]:
        download(int(tic))
