"""ESO pointings and image footprints, plus the IRSA 2MASS field and Gaia motion."""

import csv
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from extra669_ir import btjd
from gaia669_epoch_inputs import comparison
from ground import hip
from independent_flux import btjd as hiptime
from nirc2_gaia import BASE, change
from spacecraft_fetch import ESO, get, tap
from toi669_inputs import CLOCK, raw
from toi707_events import dt
from toi707_inputs import SIGNAL
from toi707_other import btime

warnings.filterwarnings("ignore", category=FITSFixedWarning)
HERE = Path(__file__).resolve().parent
COORD = SkyCoord(158.90070270991, -5.18136347941, unit="deg")
# Mean of the 18 K and Br-gamma images from the cycle 31 sky projection.
KECK = Time(58644.24913060185, format="mjd", scale="utc")


def fetch():
    raw.mkdir(exist_ok=True)
    queries = {}
    for key, ra, dec in [
        ("TOI669", 158.90066, -5.18168),
        ("HIP", 26.2093, -18.4014),
        ("TOI707", 98.729583, -67.537275),
    ]:
        cols = "obs_publisher_did,obs_id,obs_collection,dataproduct_type,target_name,s_ra,s_dec,instrument_name,t_min,t_max,t_exptime,em_min,em_max,access_estsize"
        queries["images46_" + key] = tap(
            ESO,
            f"select top 3000 {cols} from ivoa.obscore where dataproduct_type='image' and 1=contains(point('ICRS',{ra},{dec}),s_region)",
        )
    queries["twomass46"] = tap(
        "https://irsa.ipac.caltech.edu/TAP/sync",
        "select top 8000 designation,ra,dec,j_m,h_m,k_m,ph_qual from fp_psc where 1=contains(point('ICRS',ra,dec),circle('ICRS',158.900703,-5.1813635,0.118))",
    )
    get(queries)
    with (HERE / "vista46.tsv").open() as f:
        pins = list(csv.DictReader(f, delimiter="\t"))
    fields = []
    for key, fn, clock in [
        ("TOI669", btjd, CLOCK["c"]),
        ("HIP", lambda m: hiptime(m, "MJD"), hip["short"]),
        ("TOI707", btime, SIGNAL),
    ]:
        d = pd.read_csv(raw / ("images46_" + key))
        assert len(d) < 3000
        for name, g in d.groupby("instrument_name"):
            if key == "TOI669" and name == "VIRCAM":
                assert {v.split("?")[-1] + ".fits" for v in g.obs_publisher_did} == {
                    r["file"] for r in pins if r["selection"] == "footprint"
                }
            h = dt(fn((g.t_min + g.t_max).to_numpy() / 2), clock)
            fields.append(
                {
                    "star": key,
                    "instrument": name,
                    "products": len(g),
                    "midpoints": g.t_min.nunique(),
                    "nearest_h": min(abs(h)),
                    "inside": sum(abs(h) < clock[2] / 2),
                }
            )
    pd.DataFrame(fields).to_csv("vista46_fields.csv", index=False, float_format="%.10g")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(comparison, pins))
    return pins


def geometry():
    pins = fetch()
    catalog = pd.read_csv(raw / "twomass46").sort_values("designation")
    assert len(catalog) < 8000
    star = catalog[catalog.designation == "10353615-0510540"].iloc[0]
    np.testing.assert_allclose([star.j_m, star.h_m, star.k_m], [9.557, 9.215, 9.134])
    peak = pd.read_csv(BASE / "nirc2_gaia.csv").query("model=='comoving'").iloc[0]
    pos = np.array([peak.east_mas, peak.north_mas])
    table = []
    seen = set()
    for pin in pins:
        with fits.open(raw / pin["file"]) as hd:
            multi = pin["product"] == "stack"
            assert len(hd) == (17 if multi else 2)
            primary = hd[0 if multi else 1].header
            band = primary["FILTER"]
            time = Time(
                [primary["MJD-OBS"] + primary["EXPTIME"] / 172800],
                format="mjd",
                scale="utc",
            )
            from astropy import units as u

            delta = change(time, Time(2016.0, format="jyear", scale="tcb"))[0]
            star_now = COORD.spherical_offsets_by(-delta[0] * u.mas, -delta[1] * u.mas)
            shift = change(time, KECK)[0]
            matches = []
            for j in range(1, len(hd)):
                wcs = WCS(hd[j].header)
                x, y = wcs.all_world2pix([[star_now.ra.deg, star_now.dec.deg]], 0)[0]
                ny, nx = hd[j].shape
                if 20 < x < nx - 20 and 20 < y < ny - 20:
                    matches.append((j, x, y, wcs))
            assert len(matches) == (1 if pin["selection"] == "footprint" else 0)
            rec = {
                "file": pin["file"],
                "selection": pin["selection"],
                "product": pin["product"],
                "band": band,
                "mjd": time.mjd.item(),
                "chip": 0,
                "used": False,
            }
            table.append(rec)
            if not matches:
                continue
            j, x, y, w = matches[0]
            h = hd[j].header
            rec.update(
                chip=j, x=x, y=y, seeing_as=h["PSF_FWHM"], saturation_ab=h["ABMAGSAT"]
            )
            if not multi:
                continue
            prov = {
                primary[k] for k in primary if k.startswith("PROV") and k[4:].isdigit()
            }
            assert prov and seen.isdisjoint(prov)
            seen.update(prov)
            rec.update(
                used=True,
                raw_frames=len(prov),
                bg_east_mas=pos[0] + shift[0],
                bg_north_mas=pos[1] + shift[1],
            )
            offsets = {"common": pos, "distant": pos + shift}
            yield rec, w, hd[j].data.astype(float), h, catalog, offsets
    t = pd.DataFrame(table)
    t.to_csv("vista46_geometry.csv", index=False, float_format="%.12g")
    print("Independent raw frames", len(seen))


if __name__ == "__main__":
    for rec, *_ in geometry():
        print(rec["file"], rec["chip"], rec["band"], flush=True)
