"""Query Gaia DR3 around the star through VizieR."""

import sys
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits

from kcatalog import D

if __name__ == "__main__":
    key = int(sys.argv[1]) if len(sys.argv)>1 else 10130039
    hd = fits.getheader(next((D/"lc").glob(f"{key}-*.fits")))
    x, y = hd["RA_OBJ"], hd["DEC_OBJ"]
    for host in [
        "vizier.cds.unistra.fr",
        "vizier.cfa.harvard.edu",
        "vizier.u-strasbg.fr",
    ]:
        try:
            url = f"https://{host}/viz-bin/asu-tsv"
            params = {
                "-source": "I/355/gaiadr3",
                "-c": f"{x} {y}",
                "-c.rs": 90,
                "-out": "Source,RA_ICRS,DE_ICRS,Gmag,RPmag,Plx,pmRA,pmDE,RUWE",
                "-sort": "Gmag",
                "-out.max": 1000,
            }
            if (D/f"{key}-vizier.tsv").exists():
                path=D/f"{key}-vizier.tsv"
            else:
                r = requests.get(url, params=params, timeout=18)
                print(host, r.status_code, len(r.content), flush=True)
                if not r.ok or "RA_ICRS" not in r.text:
                    continue
                path = D / f"{key}-vizier.tsv"
                path.write_bytes(r.content)
            a = pd.read_csv(path, sep="\t", comment="#", dtype=str).iloc[2:].copy()
            a.columns = a.columns.str.strip()
            co = SkyCoord(a.RA_ICRS.astype(float), a.DE_ICRS.astype(float), unit="deg")
            a["separation"] = co[SkyCoord(x,y,unit="deg").separation(co).argmin()].separation(co).arcsec
            print(a.sort_values("separation").head(6).to_string(index=False))
            a.to_csv(D / f"gaia{key}.csv", index=False)
            break
        except Exception as exc:
            print(str(exc)[:160])
