"""Cross-identify exposures before testing the fixed TESS phase in other reductions."""

import numpy as np
import pandas as pd
from pathlib import Path
from astropy.time import Time
from astropy.io import fits
from astropy.coordinates import EarthLocation
from independent_flux import gaia, btjd, star
from cheops import parse
from join import esps, table, fit


def geneva():
    cols = {}
    for blob in parse(Path("raw/daceHIP8152").read_bytes())[1]:
        a = parse(blob)
        k = a[1][0].decode()
        if 8 in a:
            cols[k] = np.frombuffer(a[8][0], "<f8")
        if 11 in a:
            cols[k] = [r.decode() for r in a[11]]
        if 10 in a:
            cols[k] = list(a[10][0])
    d = pd.DataFrame(cols)
    assert d.drs_qc.eq(1).all() and d.instrument_group.eq("ESPRESSO").all()
    return d.assign(
        BJD=d.rjd + 2400000, RVel=d.rv - 41400, e_RVel=d.rv_err, Inst="ESPRESSO"
    )


def crossmatch():
    h = table().sort_values("BJD")
    a = np.array(
        [
            float(l.split()[2])
            for l in Path("raw/akarv").read_text().splitlines()
            if l.startswith("HIP 8152") and "245" in l
        ]
    )
    np.testing.assert_allclose(np.sort(a), h.BJD, rtol=0, atol=1e-6)
    d = (
        pd.read_csv("raw/koa_hires2")
        .query("targname=='HIP8152' and iodin=='T' and exptime>10")
        .sort_values("mjd")
    )
    obs = EarthLocation.from_geodetic(-155.4783, 19.8283, 4160)
    t = Time(
        (d.mjd + d.exptime / 172800).to_numpy(), format="mjd", scale="utc", location=obs
    )
    delta = abs((t.tdb + t.light_travel_time(star)).jd - h.BJD.to_numpy()) * 86400
    print(
        "Keck matches",
        len(d),
        "median and maximum time difference (s)",
        np.median(delta),
        max(delta),
    )
    assert len(d) == len(h) and max(delta) < 300
    return h


def gaia_rv():
    a = gaia("rv")
    a = a[a.rv_validity_flag & (a.radial_velocity_error > 0)].copy()
    return pd.DataFrame(
        dict(
            BJD=btjd(a.obs_time_rv, "TCB") + 2457000,
            RVel=(a.radial_velocity.astype(float) - 41.5) * 1000,
            e_RVel=a.radial_velocity_error.astype(float) * 1000,
            Inst="Gaia",
        )
    )


def summary(label, d):
    b, e, r, w = fit(d, output=False)
    f, g, *_ = fit(d, free=True, output=False)
    return dict(
        fit=label,
        n=len(d),
        K=b[-1],
        error=e[-1],
        Z=b[-1] / e[-1],
        free_sine=f[-2],
        free_cosine=f[-1],
        cosine_error=g[-1],
    )


def run():
    hi = crossmatch()
    baseline = esps().sort_values("BJD")
    g = gaia_rv()
    allrv = pd.concat([hi, baseline], ignore_index=True)
    rows = [
        summary("ESO + Keck", allrv),
        summary("Gaia alone", g),
        summary("ESO + Keck + Gaia", pd.concat([allrv, g], ignore_index=True)),
    ]
    for k, v in geneva().groupby("source_product_file_ext"):
        v = v.sort_values("BJD")
        assert v.file_rootname.nunique() == len(v) == 26
        assert set(v.file_rootname) == {
            fits.getheader(p)["PROV1"] for p in Path("raw").glob("*.head")
        }
        np.testing.assert_allclose(v.BJD, baseline.BJD, atol=60 / 86400, rtol=0)
        rows.append(summary(k, v))
        rows.append(summary(k + " + Keck", pd.concat([hi, v], ignore_index=True)))
    a = pd.DataFrame(rows)
    print(a.round(4).to_string(index=False))
    a.to_csv("independent_rv.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    run()
