import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

from lightcurves import search


def get(arg):
    url, p = arg
    if p.exists():
        return
    r = requests.get(url, timeout=140)
    print(r.status_code, p, len(r.content), flush=True)
    if r.ok:
        p.write_bytes(r.content)


def fields(tic):
    h = fits.getheader(next(Path("data/lc").glob(f"{tic}-*.fits")))
    ra, dec = h["RA_OBJ"], h["DEC_OBJ"]
    print(tic, ra, dec, h.get("PMRA"), h.get("PMDEC"))
    url = f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={dec}"
    jobs = [
        (url, Path(f"data/{tic}-sectors.json")),
        (
            f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}",
            Path(f"data/{tic}-exofop.html"),
        ),
        (f"https://tessebs.villanova.edu/{tic:010d}", Path(f"data/{tic}-eb.html")),
    ]
    for obs in search([tic]):
        _, s, tid, _, _ = obs.split("-")
        d = "/".join(tid[i : i + 4] for i in range(0, 16, 4))
        jobs.append(
            (
                f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{s}/{d}/{obs}_tp.fits",
                Path(f"data/{tic}-{int(s[1:])}-tp.fits"),
            )
        )
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(get, jobs))


if __name__ == "__main__":
    for tic in sys.argv[1:]:
        fields(int(tic))
