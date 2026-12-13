"""Attempt two additional TESSCut epochs for TOI-2457."""

from concurrent.futures import ThreadPoolExecutor

from astropy.io import fits

from fields import get
from gather3 import D


def sector(s):
    h = fits.getheader(D / "117799904-32.fits")
    x, y = h["RA_OBJ"], h["DEC_OBJ"]
    u = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={x}&dec={y}&x=11&y=11&units=px&sector={s}"
    get((u, D / f"117799904-s{s}.zip"))


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(sector, [5, 110]))
