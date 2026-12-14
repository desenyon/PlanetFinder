"""Search the ESO raw index. Verify EMMI identity and phase before attempting extraction."""

import io
import subprocess

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from gaia669_epoch_inputs import canonical_digest
from spacecraft_fetch import ESO, get, tap
from toi669_inputs import raw
from toi707_inputs import SIGNAL
from toi707_other import btime
from vista46_inputs import BASE, HERE

FIELDS = [
    ("HIP", 26.2093, -18.4014),
    ("TOI669", 158.90066, -5.18168),
    ("TOI707", 98.729583, -67.537275),
]


def search():
    raw.mkdir(exist_ok=True)
    queries = {}
    for key, ra, dec in FIELDS:
        queries["eso47_" + key] = tap(
            ESO,
            f"select top 5000 dp_id,instrument,object,dp_tech,mjd_obs,ra,dec from dbo.raw where ra between {ra - 0.065} and {ra + 0.065} and dec between {dec - 0.065} and {dec + 0.065} and dp_cat='SCIENCE'",
        )
    queries["tyc47"] = tap(
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        "select basic.main_id,ra,dec,pmra,pmdec,ident.id from basic join ident on basic.oid=ident.oidref where ident.id in ('TYC 9177-92-1','TOI-707','TIC 167342439')",
    )
    get(queries)
    tyc = pd.read_csv(raw / "tyc47")
    assert (
        set(tyc.id) == {"TYC 9177-92-1", "TOI-707", "TIC 167342439"}
        and tyc.main_id.nunique() == 1
    )
    target = SkyCoord(tyc.ra[0], tyc.dec[0], unit="deg")
    counts = []
    for key, _, _ in FIELDS:
        d = pd.read_csv(raw / ("eso47_" + key))
        assert len(d) < 5000 and d.dp_id.is_unique
        for (inst, mode), g in d.groupby(["instrument", "dp_tech"]):
            counts.append(
                {
                    "field": key,
                    "instrument": inst,
                    "mode": mode,
                    "records": len(g),
                    "start": g.mjd_obs.min(),
                    "end": g.mjd_obs.max(),
                }
            )
    pd.DataFrame(counts).to_csv(
        "emmi47_inventory.csv", index=False, float_format="%.12g"
    )
    return target, d[d.instrument == "EMMI"].set_index("dp_id")


def read(row):
    path = raw / row.file
    if not path.exists():
        r = requests.get(row.url, timeout=120, auth=lambda r: r)
        r.raise_for_status()
        content = r.content
    else:
        content = path.read_bytes()
    # ESO adds a timestamped hotfly card before LZW compression. Verify
    # the decompressed file excluding that processing stamp alone.
    uncompressed = subprocess.run(
        ["gzip", "-dc"], input=content, capture_output=True, check=True
    ).stdout
    if canonical_digest(uncompressed) != row.canonical_sha256:
        raise ValueError(path)
    if not path.exists():
        path.write_bytes(content)
    with fits.open(io.BytesIO(uncompressed)) as hd:
        assert len(hd) == 3 and hd[1].shape == hd[2].shape == (4110, 2076)
        return hd[0].header


def run():
    target, idx = search()
    pins = pd.read_csv(HERE / "emmi47.tsv", sep="\t")
    assert set(idx.index + ".fits") == set(pins.file)
    output = []
    for row in pins.itertuples():
        h = read(row)
        assert h["OBJECT"] == idx.loc[row.file[:-5], "object"] == "T_9177_92_1"
        assert (
            h["ESO TEL TARG ALPHA"] == 63455.14 and h["ESO TEL TARG DELTA"] == -673214.2
        )
        intended = SkyCoord("06h34m55.14s -67d32m14.2s")
        output.append(
            {
                "file": row.file,
                "mjd": h["MJD-OBS"] + h["EXPTIME"] / 172800,
                "program": h["ESO OBS PROG ID"],
                "seconds": h["EXPTIME"],
                "target_offset_as": intended.separation(target).arcsec,
            }
        )
    d = pd.DataFrame(output).sort_values("mjd")
    d["btjd"] = btime(d.mjd.values)
    p, t, _ = SIGNAL
    d["phase"] = ((d.btjd - t) / p) % 1
    fit = pd.read_csv(BASE / "spec38_toi707.csv").query(
        "model=='both' and not equal_nights"
    )
    k = fit.K_ms.item()
    d["rv_ms"] = -k * np.sin(d.phase * 2 * np.pi)
    d["delta_ms"] = d.rv_ms - d.rv_ms.iloc[0]
    d["max_delta_ms"] = 2 * k * np.abs(np.sin(np.pi * (d.btjd - d.btjd.iloc[0]) / p))
    d.to_csv("emmi47_clock.csv", index=False, float_format="%.13g")
    print("EMMI leverage at fixed phase (m/s)", d.delta_ms.iloc[-1])


if __name__ == "__main__":
    run()
