"""Distinguish TESS footprints from active pixels outside the two-minute sample."""

import io
import json
import zipfile

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from spacecraft_fetch import get
from toi669_inputs import raw, shape
from toi707_inputs import SECTORS, SIGNAL, TIC

EDGE = [27, 37, 63, 68]
RA, DEC = 98.72958333, -67.537275
QLP = "https://archive.stsci.edu/hlsps/qlp/s0037/0000/0001/6734/2439/hlsp_qlp_tess_ffi_s0037-0000000167342439_tess_v01_llc.fits"


def run():
    q = {
        "qlpalt37": (QLP, {}),
        "tess707": (
            "https://mast.stsci.edu/tesscut/api/v0.1/sector",
            {"ra": str(RA), "dec": str(DEC)},
        ),
    }
    for n in EDGE:
        q[f"c{n}.zip"] = (
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            {
                "ra": str(RA),
                "dec": str(DEC),
                "x": 13,
                "y": 13,
                "units": "px",
                "sector": n,
            },
        )
    get(q)
    visits = json.loads((raw / "tess707").read_text())["results"]
    assert sorted(int(s["sector"]) for s in visits) == sorted(SECTORS + EDGE)
    rows = []
    for n in EDGE:
        with zipfile.ZipFile(raw / f"c{n}.zip") as archive:
            paths = [s for s in archive.namelist() if s.endswith(".fits")]
            assert len(paths) == 1
            blob = io.BytesIO(archive.read(paths[0]))
        with fits.open(blob) as hd:
            assert hd[0].header["SECTOR"] == n
            d = hd[1].data
            w = WCS(hd[2].header)
            x, y = w.all_world2pix([[RA, DEC]], 0)[0]
            h = hd[1].header
            col = h["1CRV5P"] + x + 1 - h["1CRP5P"]
            row = h["2CRV5P"] + y + 1 - h["2CRP5P"]
            # One-based TESS physical coordinates, science columns 45 through 2092.
            active = 44.5 <= col < 2092.5 and 0.5 <= row < 2048.5
            yy, xx = round(y), round(x)
            med = np.nanmedian(d["FLUX"][:, yy, xx])
            rows.append(
                {
                    "sector": n,
                    "product": "TESSCut",
                    "x": col,
                    "y": row,
                    "active": active,
                    "median_pixel": med,
                    "frames": len(d),
                    "start": d["TIME"].min(),
                    "end": d["TIME"].max(),
                    "inside": sum(shape(d["TIME"], SIGNAL) > 0),
                }
            )
    with fits.open(raw / "qlpalt37") as h:
        assert h[0].header["SECTOR"] == 37 and h[0].header["TICID"] == TIC
        d = h[1].data
        rows.append(
            {
                "sector": 37,
                "product": "QLP",
                "frames": len(d),
                "start": d["TIME"].min(),
                "end": d["TIME"].max(),
                "inside": sum(shape(d["TIME"], SIGNAL) > 0),
            }
        )
    out = pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv("toi707_edges.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
