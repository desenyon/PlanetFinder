"""VST-ATLAS response to companions at fixed TOI-669 positions and flux ratios."""

from concurrent.futures import ThreadPoolExecutor

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from gaia669_epoch_inputs import comparison
from moving669_recovery import ratio
from nirc2_gaia import BASE, change
from spacecraft_fetch import get, tap
from toi669_inputs import raw
from vista46_fit import R, X, Y, patch, test
from vista46_inputs import COORD, HERE, KECK

PPM = (500, 1000, 5000, 6000, 10000, 40000)


def acquire():
    raw.mkdir(exist_ok=True)
    pins = pd.read_csv(HERE / "vst47.tsv", sep="\t")
    get(
        {
            "twomass46": tap(
                "https://irsa.ipac.caltech.edu/TAP/sync",
                "select top 8000 designation,ra,dec,j_m,h_m,k_m,ph_qual from fp_psc where 1=contains(point('ICRS',ra,dec),circle('ICRS',158.900703,-5.1813635,0.118))",
            )
        }
    )
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(comparison, pins.to_dict("records")))
    return pins.file, pd.read_csv(raw / "twomass46").sort_values("designation")


def run():
    files, stars = acquire()
    peak = pd.read_csv(BASE / "nirc2_gaia.csv").query("model=='comoving'").iloc[0]
    pos = np.array([peak.east_mas, peak.north_mas])
    models = pd.read_csv(BASE / "moving669_rotating_eclipse.csv").query(
        "rotation_kms==10 and regime=='expanded'"
    )
    geom = []
    result = []
    seen = set()
    for fn in files:
        with fits.open(raw / fn) as hd:
            h = hd[0].header
            prov = {h[k] for k in h if k.startswith("PROV") and k[4:].isdigit()}
            assert len(hd) == 33 and len(prov) == 2 and seen.isdisjoint(prov)
            seen.update(prov)
            time = Time(
                [h["MJD-OBS"] + h["EXPTIME"] / 172800], format="mjd", scale="utc"
            )
            delta = change(time, Time(2016.0, format="jyear", scale="tcb"))[0]
            coord = COORD.spherical_offsets_by(-delta[0] * u.mas, -delta[1] * u.mas)
            offsets = {"common": pos, "distant": pos + change(time, KECK)[0]}
            matches = []
            for j in range(1, len(hd)):
                w = WCS(hd[j].header)
                x, y = w.all_world2pix([[coord.ra.deg, coord.dec.deg]], 0)[0]
                ny, nx = hd[j].shape
                edge = min(x, y, nx - 1 - x, ny - 1 - y)
                if edge >= 0:
                    matches.append((j, x, y, edge, w))
            assert len(matches) == 1
            j, x, y, edge, w = matches[0]
            band = h["FILTER"][0]
            header = hd[j].header
            rec = {
                "file": fn,
                "band": band,
                "mjd": time.mjd.item(),
                "chip": j,
                "x": x,
                "y": y,
                "edge_px": edge,
                "seeing_as": header["PSF_FWHM"],
                "distant_as": np.linalg.norm(offsets["distant"]) / 1000,
                "selection": "edge",
            }
            geom.append(rec)
            if edge < R:
                continue
            image = hd[j].data.astype(float)
            stamp, origin = patch(image, x, y)
            radius = np.hypot(X - origin[0], Y - origin[1])
            size = radius[(stamp >= 40000) & (radius <= 18)].max(initial=0)
            rec.update(peak=stamp.max(), core_px=size, selection="saturated")
            if size > 10:
                continue
            rec["selection"] = "wings" if size else "full"
            masks = (
                [(40000, 0), (30000, 0), (50000, 0)]
                if size
                else [(40000, 0), (40000, 1.5), (40000, 3)]
            )
            if band in ("u", "z"):
                predicted = models.ppm * ratio({"u": 3550, "z": 8850}[band], 3700)
                rec.update(model_min_ppm=predicted.min(), model_max_ppm=predicted.max())
            for bound in [0.85, 2.0]:
                rows = list(
                    test(
                        rec,
                        w,
                        image,
                        header,
                        stars,
                        offsets,
                        masks=masks,
                        contrasts=np.array(PPM) * 1e-6,
                        unit=1000000,
                        bound=bound,
                    )
                )
                for n, r in enumerate(rows):
                    r.update(
                        bound_px=bound,
                        primary_mask=n < 2,
                        at_limit=max(abs(r["dx"]), abs(r["dy"])) >= bound - 1e-5,
                    )
                result.extend(rows)
                if not any(r["at_limit"] for r in rows):
                    break
            print(fn, band, rec["selection"], flush=True)
    pd.DataFrame(geom).to_csv("vst47_geometry.csv", index=False, float_format="%.12g")
    pd.DataFrame(result).to_csv("vst47_response.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
