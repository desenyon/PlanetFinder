from pathlib import Path

import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits


def neighbors():
    t = pd.read_csv("data/toi.csv")
    c = pd.read_csv("data/ctoi.csv", low_memory=False).rename(
        columns={
            "RA": "ra",
            "Dec": "dec",
            "CTOI": "toi",
            "Period (days)": "pl_orbper",
            "TIC ID": "tid",
        }
    )
    p = pd.read_csv("data/ps.csv").rename(columns={"pl_name": "toi", "tic_id": "tid"})
    t = pd.concat([t, c, p], ignore_index=True).dropna(subset=["ra", "dec"])
    coords = SkyCoord(t.ra, t.dec, unit="deg")
    for tic in sorted({i.stem.split("-")[0] for i in Path("data/lc").glob("*.fits")}):
        h = fits.getheader(next(Path("data/lc").glob(tic + "-*.fits")))
        loc = SkyCoord(h["RA_OBJ"], h["DEC_OBJ"], unit="deg")
        dist = loc.separation(coords).arcsec
        i = dist.argmin()
        print(
            tic,
            round(h["TESSMAG"], 2),
            round(h["RA_OBJ"], 6),
            round(h["DEC_OBJ"], 6),
            round(dist[i], 1),
            t.iloc[i].toi,
            t.iloc[i].pl_orbper,
        )


if __name__ == "__main__":
    neighbors()
