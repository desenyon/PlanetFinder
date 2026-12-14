"""Acquire public CHEOPS observations omitted from the ESA snapshot, by archive file key."""

import concurrent.futures as cf
import io
import json
import tarfile
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from cheops import parse
from coverage35 import analyze
from coverage35_inputs import BASE, candidates, catalogs, lightcurve
from spacecraft_fetch import get
from toi669_inputs import CLOCK, shape

BASE_URL = "https://cheops-webapp-pg.obsuksprd2.unige.ch/"
raw = Path("raw")


def batch(items):
    keys = [key for key in items if not (raw / f"{key}.fits").exists()]
    if not keys:
        return
    filters = {"file_key": {"equal": keys}}
    args = {"fileType": "lightcurves", "filters": filters, "aperture": "default"}
    resp = requests.post(
        BASE_URL + "download", data=json.dumps(args), auth=lambda x: x, timeout=100
    )
    resp.raise_for_status()
    d = requests.get(
        BASE_URL + "download/photometry/" + resp.json()["key"],
        params={"compressed": True},
        timeout=110,
        auth=lambda x: x,
    )
    d.raise_for_status()

    def save(b):
        h = fits.getheader(io.BytesIO(b), 1)
        k = h["OBSID"]
        matches = [key for key in keys if items[key] == k]
        assert len(matches) == 1
        path = raw / f"{matches[0]}.fits"
        assert not path.exists()
        path.write_bytes(b)

    if d.content.startswith(b"SIMPLE"):
        save(d.content)
    else:
        with tarfile.open(fileobj=io.BytesIO(d.content)) as tar:
            for member in tar:
                if member.isfile() and member.name.endswith(".fits"):
                    save(tar.extractfile(member).read())
    assert all((raw / f"{key}.fits").exists() for key in keys)


def fetch(g):
    jobs = [
        dict(zip(t.file_key, t.obs_id))
        for i in range(0, len(g), 30)
        for t in [g.iloc[i : i + 30]]
    ]
    with cf.ThreadPoolExecutor(3) as pool:
        list(pool.map(batch, jobs))


def packed(buf):
    """Decode packed protobuf integer columns."""
    v = shift = 0
    for num in buf:
        v += (num & 127) << shift
        if num < 128:
            yield v
            v = shift = 0
        else:
            shift += 7
    assert not shift


def listings(esa, x):
    get(
        {
            "geneva35": (
                BASE_URL + "search",
                {"limit": 30000, "sort": "{}", "filters": "{}"},
            )
        }
    )
    data = {}
    for a in map(parse, parse((raw / "geneva35").read_bytes())[1]):
        k = a[1][0].decode()
        if k in ["file_key", "obj_id_catname"]:
            data[k] = [v.decode() for v in a[11]]
        if k in ["obs_id", "visit_id"]:
            data[k] = list(packed(a[7][0]))
        if k in ["bjd_start", "bjd_end", "ra_deg", "dec_deg"]:
            data[k] = np.frombuffer(a[8][0], dtype="<f8")
        if k in ["status_published", "db_lc_available"]:
            data[k] = np.frombuffer(a[10][0], dtype="u1")
    all_rows = pd.DataFrame(data)
    assert len(all_rows) < 30000 and all_rows.file_key.is_unique
    g = all_rows[all_rows.visit_id <= 50891]
    print("Rows", len(g), g.visit_id.max(), g.obs_id.nunique())
    assert g.status_published.eq(1).all()
    g = g[g.db_lc_available == 1].copy()
    assert g[["bjd_start", "bjd_end"]].notna().all().all()
    g["version"] = g.file_key.str[-4:].astype(int)
    g = g.sort_values(["version", "file_key"]).drop_duplicates("obs_id", keep="last")
    assert len(g) == 5633 and set(esa.obs_id).issubset(g.obs_id)
    g = g[~g.obs_id.isin(esa.obs_id)].copy()
    targets = x.drop_duplicates("TIC ID")
    a = SkyCoord(targets.RA, targets.Dec, unit=("hourangle", "deg"))
    b = SkyCoord(g.ra_deg, g.dec_deg, unit="deg")
    idx, dist, _ = b.match_to_catalog_sky(a)
    second = b.match_to_catalog_sky(a, nthneighbor=2)[1]
    g["tic"] = targets.iloc[idx]["TIC ID"].to_numpy()
    g["sep"] = dist.arcsec
    print("Within 6 arcsec", sum(g.sep < 6), "ambiguous", sum(second.arcsec < 6))
    v = g.loc[(g.sep < 6) & (second.arcsec >= 6)].copy().sort_values("obs_id")
    v["left"] = v.bjd_start - 2457000
    v["right"] = v.bjd_end - 2457000
    v["file"] = v.file_key + ".fits"
    assert not v.tic.eq(164767175).any()
    assert v[v.tic == 124573851].obs_id.tolist() == [2327780]
    return v.rename(columns={"obj_id_catname": "targname"})


def inventory():
    x, ns, sg, esa = catalogs()
    v = listings(esa, x)
    prior = pd.read_csv(BASE / "legacy34_balance.csv")
    rows = []
    for tic, u in v.groupby("tic"):
        known = (
            x.loc[x["TIC ID"] == tic, "Period (days)"].dropna().tolist()
            + ns.loc[ns.tic == tic, "pl_orbper"].dropna().tolist()
        )
        for sig in candidates(sg[sg.tic == tic], known).itertuples():
            prev = ((prior.tic == tic) & (abs(prior.period - sig.period) < 1e-7)).any()
            p, e, h = sig.period, sig.t0, sig.duration_h
            mid = (u.left + u.right) / 2
            center = e + np.rint((mid - e) / p) * p
            hits = (u.left - h / 48 < center) & (center < u.right + h / 48)
            rows.append(
                {
                    "tic": int(sig.tic),
                    "target": u.targname.iloc[0],
                    "group": "velocity" if prev else "extension",
                    "p": p,
                    "t0": e,
                    "h": h,
                    "ppm": sig.depth * 1e6,
                    "visits": len(u),
                    "potential": hits.sum(),
                }
            )
    pred = pd.DataFrame(rows)
    print("Unique hosts, predictions", v.tic.nunique(), len(pred))
    pred.to_csv("geneva36_inventory.csv", index=False, float_format="%.14g")
    tests = pred[pred.potential > 0]
    sel = v[v.tic.isin(set(tests.tic) | {124573851})]
    pins = pd.read_csv(Path(__file__).with_name("geneva36.tsv"), sep="\t")
    chosen = sel.merge(pins, on=["obs_id", "file_key"], validate="one_to_one")
    assert len(pins) == len(chosen) == len(sel) == 579
    fetch(chosen)
    for r in chosen.itertuples():
        assert sha256((raw / r.file).read_bytes()).hexdigest() == r.sha256
        t, good, _, _ = lightcurve(r, [])
        assert abs(t[0] - r.left) < 1e-6 and abs(t[-1] - r.right) < 1e-6
        if r.tic == 124573851:
            checks = []
            for name, clock in CLOCK.items():
                hit = shape(t, clock) > 0
                p, e, h = clock
                dt = 24 * ((t - e + p / 2) % p - p / 2)
                checks.append(
                    {
                        "obs": r.obs_id,
                        "planet": name,
                        "frames": len(t),
                        "good": sum(good),
                        "in_window": sum(hit),
                        "retained": sum(good & hit),
                        "first_h": dt[0],
                        "last_h": dt[-1],
                    }
                )
            pd.DataFrame(checks).to_csv(
                "geneva36_toi669.csv", index=False, float_format="%.12g"
            )
    planets = pd.read_csv(raw / "duration35")
    planets["tic"] = pd.to_numeric(
        planets.tic_id.str.extract(r"TIC\s*(\d+)")[0], errors="coerce"
    )
    # TOI-2085 has no usable period for masking its known single event.
    skip = 103633672
    assert x.loc[x["TIC ID"] == skip, "Period (days)"].eq(0).all()
    assert not (planets.tic == skip).any()
    use = tests[tests.tic != skip]
    return use, chosen[chosen.tic.isin(use.tic)], x, planets


if __name__ == "__main__":
    analyze(*inventory(), "geneva36_")
