"""Screen individual image times and check overlap with earlier cycles."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from independent_flux import E, H, P, btjd, phase, raw
from spherex_fetch import IRSA, frame
from spherex_image import WARNING, center

from legacy_epochs import clock
from spacecraft_fetch import FIELDS, galex, mast


def sia(name):
    p = raw / name
    assert b'name="QUERY_STATUS" value="OK"' in p.read_bytes() or name == "shahot"
    return Table.read(p, format="votable", use_names_over_ids=True)


def checks():
    assert len(sia("shahot")) > 0 and len(mast("jwcontrol")) > 0
    assert not len(sia("sha")) and not mast("jwfull")
    for name in [*FIELDS, "nearir", "nearjw", "ngtscover", "ngtswide", "cat0", "cat1"]:
        d = pd.read_csv(raw / name)
        assert len(d.columns) >= 4 and d.empty, name
    for name in ["masth", "mastj"]:
        assert pd.read_csv(raw / name).n.tolist() == [0]
    m = pd.DataFrame(mast("mastr"))
    print(m.groupby("obs_collection").size())
    assert not m.obs_collection.isin(["HST", "JWST", "Kepler", "K2"]).any()
    assert all(
        "TESS" in str(v).upper() or v.startswith("hlsp_tica_")
        for v in m.query("obs_collection=='HLSP'").obs_id
    )
    s = (raw / "hip3").read_text()
    assert "I/239/tyc_main" in s and "5855  2286 1" in s


def label(d):
    d = d.copy()
    t = btjd((d.t_min + d.t_max) / 2, "MJD")
    d["dt_hr"] = phase(t, P, E)
    d["epoch"] = np.rint((t - E) / P).astype(int)
    d["hit"] = abs(d.dt_hr) < H / 2
    A = np.stack([np.ones(len(d)), d.epoch], axis=1)
    d["clock_min"] = np.sqrt(((A @ clock()) * A).sum(axis=1))
    # Conservative edge including duration and a three-sigma linear clock error.
    d["possible"] = (
        abs(d.dt_hr) < H / 2 + (d.t_max - d.t_min) * 12 + 3 * d.clock_min / 60
    )
    return d


def uv():
    rows = []
    for f in sorted(galex()):
        a, h = fits.getdata(raw / f, header=True)
        t = Time([h["EXPSTART"], h["EXPEND"]], format="unix", scale="utc")
        assert abs((t[0] - Time(h["OBS-DATE"] + "T" + h["TIME-OBS"])).sec) < 1
        assert 0 < h["EXPTIME"] <= (t[1] - t[0]).sec + 0.1 < 120
        yr = t[0].jyear - 2017.5
        ra = 26.209202194235456 - 87.1876 * yr / (
            3600000 * np.cos(np.deg2rad(-18.40145))
        )
        dec = -18.401445887520197 - 110.7289 * yr / 3600000
        x, y = np.rint(WCS(h).world_to_pixel_values(ra, dec)).astype(int)
        assert 0 <= x < a.shape[1] and 0 <= y < a.shape[0] and a[y, x] > 0
        rows.append(
            {
                "visit": f.split("-")[0],
                "band": f.split("-")[1],
                "utc": t[0].isot,
                "span_s": round((t[1] - t[0]).sec),
                "live_s": h["EXPTIME"],
                "exposure_s": a[y, x],
                "t_min": t[0].mjd,
                "t_max": t[1].mjd,
            }
        )
    return label(pd.DataFrame(rows))


def compare(d):
    neo = d.query("obs_collection=='neowiser' and hit").drop_duplicates("t_min")
    old = Table.read(raw / "neo.tbl", format="ascii.ipac").to_pandas()
    delta = (
        np.min(abs(neo.t_min.to_numpy()[:, None] - old.mjd.to_numpy()[None, :]), axis=1)
        * 86400
    )
    print("NEOWISE maximum nearest match (s)", delta.max())
    assert (delta < 6).all()
    sp = d[d.obs_collection.str.startswith("spherex_") & d.hit]
    old = pd.read_csv(
        Path(__file__).resolve().parents[1] / "measurements/spherex_windows.csv"
    )
    old = old[old.hit]
    base = set(zip(old.obs_id, "SPHEREx-D" + old.band.astype(str)))
    found = set(zip(sp.obs_id, sp.energy_bandpassname))
    assert base <= found and found - base == {("2025W27_2A_0688_3", "SPHEREx-D4")}
    r = sp[
        (sp.obs_id == "2025W27_2A_0688_3") & (sp.energy_bandpassname == "SPHEREx-D4")
    ].iloc[0]
    frame(r.access_url.removeprefix(IRSA))
    with fits.open(raw / r.access_url.split("/")[-1]) as a:
        h = a["IMAGE"].header
        assert h["OBSID"] == r.obs_id and h["DETECTOR"] == 4
        x, y = center(h)
        ny, nx = a["IMAGE"].shape
        edge = min(x + 0.5, nx - 0.5 - x, y + 0.5, ny - 0.5 - y)
        j, i = np.indices((ny, nx))
        bits = np.bitwise_or.reduce(
            a["FLAGS"].data[np.hypot(i - x, j - y) <= 2.5], initial=0
        )
        print("D4 edge (pixels), warning bits", edge, bits & WARNING)
        assert edge < 2.5 and bits & 2


def summarize(s, d):
    return {
        "collection": s,
        "products": len(d),
        "starts": d.t_min.nunique(),
        "in_window": d.hit.sum(),
        "in_starts": d.loc[d.hit, "t_min"].nunique(),
        "epochs": d.loc[d.hit, "epoch"].nunique(),
        "nearest_hr": min(abs(d.dt_hr)),
        "possible_starts": d.loc[d.possible, "t_min"].nunique(),
    }


if __name__ == "__main__":
    checks()
    g = uv()
    g.drop(columns=["t_min", "t_max"]).to_csv(
        "galex_epochs.csv", index=False, float_format="%.8g"
    )
    d = sia("irall")[
        [
            "obs_id",
            "obs_collection",
            "dataproduct_subtype",
            "energy_bandpassname",
            "access_url",
            "t_min",
            "t_max",
        ]
    ].to_pandas()
    d = label(
        d[(d.dataproduct_subtype == "science") & ((d.t_max - d.t_min).between(0, 0.02))]
    )
    compare(d)
    eso = label(pd.read_csv(raw / "csa").query("dataproduct_type=='image'"))
    rows = [summarize("GALEX", g)]
    for df in [eso, d]:
        rows.extend(summarize(s, v) for s, v in df.groupby("obs_collection"))
    out = pd.DataFrame(rows)
    out.to_csv("image_epochs.csv", index=False, float_format="%.8g")
    print(out.to_string(index=False))
