"""Compare the independent evidence for both clocks in TOI-2457."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits

from gather3 import D, R
from hunt3 import cats, observations
from pixels3 import localize
from sector110 import TIC, E, H, P, image_curve
from separate3 import clean, exclude
from validation import depths, summary
from vet import predictions


def gaia():
    h = fits.getheader(D / f"{TIC}-32.fits")
    ra, dec = h["RA_OBJ"], h["DEC_OBJ"]
    query = f"""SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.025)) ORDER BY phot_g_mean_mag"""
    for site in [
        "https://gaia.aip.de/tap/sync",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        "https://gaia.ari.uni-heidelberg.de/tap/sync",
    ]:
        try:
            resp = requests.get(
                site,
                params={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "QUERY": query,
                },
                timeout=20,
            )
            if resp.ok and "phot_g_mean_mag" in resp.text:
                path = D / "gaia2457.csv"
                path.write_bytes(resp.content)
                a = pd.read_csv(path)
                pos = SkyCoord(a.ra, a.dec, unit="deg")
                print(site, len(a), pos[0].separation(pos).arcsec)
                print(a.head(4))
                break
        except Exception as exc:
            print(str(exc)[:110])
    return ra, dec


if __name__ == "__main__":
    fit = np.load(R / "2457_outer.npz")
    p, e, h, d = [float(fit[k]) for k in "pehd"]
    cats()[TIC] = []
    obs = observations(TIC, True)
    earlier = observations(TIC)
    variants = []
    for radius in [1.0, 1.65, 2.1, 2.5]:
        os = clean([image_curve(radius)])
        a = depths(os, p, e, h)
        b = depths(exclude(os, p, e, 3.5), P, E, H)
        variants.append([radius, len(a), *summary(a), len(b), *summary(b)])
    pd.DataFrame(
        variants,
        columns="radius n_outer outer err_outer n_inner inner err_inner".split(),
    ).to_csv(R / "apertures2457.csv", index=False)
    print("Alternative apertures", variants, flush=True)
    a = clean(earlier + obs + [image_curve()])
    for per in [p, 14.1993537532126, p * 154 / 153, p * 154 / 155, p / 2, p / 3]:
        rows = depths(a, per, e, h)
        print("outer test", per, len(rows), np.round(summary(rows), 2), flush=True)
    cats()[TIC] = [(p, e + 2457000, 3.5)]
    localize(SimpleNamespace(tic=TIC, p=P, epoch=E, h=H), suffix="_separate")
    ra, dec = gaia()
    predictions(p, e, h, fit["cov"], ra, dec, "r3/outer_")
