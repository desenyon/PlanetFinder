"""Join DACE spectroscopy metadata and the standard velocity product to survey hosts."""

import json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from cheops import parse
from coverage35_inputs import BASE, catalogs, raw
from geneva36 import packed

ROOT = "https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/"


def query(file, endpoint, limit, filters):
    path = raw / file
    if path.exists():
        return path.read_bytes()
    r = requests.get(
        ROOT + endpoint,
        params={"limit": limit, "filters": json.dumps(filters), "sort": "{}"},
        auth=lambda x: x,
        timeout=100,
    )
    r.raise_for_status()
    if r.content and not r.content.startswith(b"\n"):
        raise ValueError(file)
    path.write_bytes(r.content)
    return r.content


def table(content, fields):
    out = {}
    for a in map(parse, parse(content).get(1, [])):
        k = a[1][0].decode()
        if k not in fields:
            continue
        if 11 in a:
            out[k] = [v.decode() for v in a[11]]
        elif 8 in a:
            out[k] = np.frombuffer(a[8][0], "<f8")
        elif 9 in a:
            out[k] = np.frombuffer(a[9][0], "<f4")
        elif 10 in a:
            out[k] = np.frombuffer(a[10][0], dtype="u1")
        elif 7 in a:
            out[k] = list(packed(a[7][0]))
    assert not content or set(out) == set(fields)
    return pd.DataFrame(out)


def search(row):
    tic, ra, dec = row
    content = query(
        "spec36" + str(tic),
        "search/",
        5000,
        {"pos": {"ra": ra, "dec": dec, "radius": 0.04}},
    )
    a = table(
        content,
        [
            "target_catname",
            "instrument_name",
            "date_night",
            "ra_deg",
            "dec_deg",
            "obs_start_mjd",
            "file_rootname",
            "has_rv",
        ],
    )
    assert len(a) < 5000
    if not len(a):
        return None
    a["tic"] = tic
    a["sep"] = (
        SkyCoord(a.ra_deg, a.dec_deg, unit="deg")
        .separation(SkyCoord(ra, dec, unit="deg"))
        .arcsec
    )
    return a


def series(row):
    tic, name = row
    content = query(
        "rvc" + str(tic),
        "target/" + quote(name, safe="") + "/timeseries/radial-velocities",
        10000,
        {},
    )
    a = table(
        content,
        [
            "file_rootname",
            "rjd",
            "rv",
            "rv_err",
            "ins_mode",
            "instrument_name",
            "drs_qc",
            "is_latest_drs",
            "source_product_file_ext",
            "status_public",
            "ccf_bispan",
            "ccf_fwhm",
            "spectro_smw",
            "texp",
        ],
    )
    assert 0 < len(a) < 10000
    a["tic"] = tic
    return a


def inputs():
    x, ns, sg, _ = catalogs()
    prior = pd.read_csv(BASE / "legacy34_balance.csv")
    phot = pd.concat(
        [
            pd.read_csv(BASE / (k + "_joint.csv")).query("mode=='linear'")
            for k in ["coverage35", "geneva36"]
        ]
    ).drop_duplicates(["tic", "p"])
    entries = list(zip(prior.tic, prior.period)) + list(zip(phot.tic, phot.p))
    assert len(entries) == 142
    trials = []
    for tic, p in entries:
        a = sg[(sg.tic == tic) & (abs(sg.period - p) < 1e-7)]
        assert len(a) == 1
        trials.append(a.iloc[0])
    trials = pd.DataFrame(trials).drop_duplicates(["tic", "period"])
    assert trials.tic.nunique() == 110
    return observe(trials, x, ns, "spec37")


def observe(trials, x, ns, prefix):
    stars = x.drop_duplicates("TIC ID")
    stars = stars[stars["TIC ID"].isin(trials.tic)]
    assert len(stars) == trials.tic.nunique()
    coords = SkyCoord(stars.RA, stars.Dec, unit=("hourangle", "deg"))
    q = [
        (int(tic), round(s.ra.deg, 7), round(s.dec.deg, 7))
        for tic, s in zip(stars["TIC ID"], coords)
    ]
    with ThreadPoolExecutor(3) as pool:
        meta = pd.concat(list(pool.map(search, q)), ignore_index=True)
    assert meta.file_rootname.is_unique
    inside = meta[(meta.sep < 6) & (meta.has_rv == 1)].copy()
    n = (
        inside.groupby(["tic", "target_catname"])
        .date_night.nunique()
        .reset_index()
        .sort_values(["date_night", "target_catname"], ascending=[False, True])
        .drop_duplicates("tic")
    )
    eligible = inside.groupby("tic").date_night.nunique()
    names = n.loc[n.tic.isin(eligible[eligible >= 12].index), ["tic", "target_catname"]]
    with ThreadPoolExecutor(3) as pool:
        rv = pd.concat(
            list(pool.map(series, names.itertuples(index=False, name=None))),
            ignore_index=True,
        )
    std = rv[
        (rv.source_product_file_ext == "POSTDRS_A")
        & (rv.is_latest_drs == 1)
        & (rv.status_public == 1)
    ]
    d = inside.merge(
        std, on=["tic", "file_rootname", "instrument_name"], validate="one_to_one"
    )
    print(
        "Predictions, cones, catalog, within 6 arcsec with RV, series, products, standard, matched:",
        len(trials),
        len(q),
        len(meta),
        len(inside),
        len(names),
        len(rv),
        len(std),
        len(d),
    )
    # Check the date convention against UTC shutter opening, allowing light travel time.
    dt = d.rjd - d.obs_start_mjd - d.texp / 172800 - 0.5
    d["bad_time"] = ~(abs(dt) < 0.01)
    d["t"] = d.rjd - 57000
    d["night"] = d.date_night
    d["Inst"] = d.instrument_name + "_" + d.ins_mode
    d["RVel"] = d.rv
    d["e_RVel"] = d.rv_err
    oldharps = set(pd.read_csv(BASE / "harps_screen.csv").tic)
    d["previous"] = (
        d.tic.isin(oldharps) & d.instrument_name.str.startswith("HARPS")
    ) | (d.tic == 164767175)
    rows = []
    for tic, ra, dec in sorted(q):
        s = meta[meta.tic == tic]
        target = inside[inside.tic == tic]
        g = d[d.tic == tic]
        rows.append(
            {
                "tic": tic,
                "predictions": sum(trials.tic == tic),
                "cone": len(s),
                "distant": sum(s.sep >= 6),
                "rv_files": len(target),
                "nights": target.date_night.nunique(),
                "standard": len(g),
                "time_cut": sum(g.bad_time),
                "previous": sum(g.previous),
                "qc_pass": sum((~g.bad_time) & (~g.previous) & (g.drs_qc == 1)),
                "instruments": "+".join(sorted(g.instrument_name.unique())),
            }
        )
    pd.DataFrame(rows).to_csv(prefix + "_inventory.csv", index=False)
    planets = pd.read_csv(raw / "duration35")
    planets["tic"] = pd.to_numeric(
        planets.tic_id.str.extract(r"TIC\s*(\d+)")[0], errors="coerce"
    )
    return (
        trials,
        x,
        ns,
        planets,
        d[(~d.previous) & (~d.bad_time)].sort_values(["tic", "t"]),
    )


if __name__ == "__main__":
    inputs()
