"""Match independent CHEOPS visits to fixed TESS predictions, before using flux."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from legacy_survey import BASE, candidates
from spacecraft_fetch import ESA, get, tap
from survey_inputs import ROOT, SIG, H
from toi669_inputs import check, raw

HD = 256364928
COUNT = "count(*) as n"
FIELDS = (
    "top 50000 obs_id,targname,ra_deg,dec_deg,v_start_u,v_stop_u,sci_cor_lc_opt_link"
)
DUR = "select pl_name,tic_id,pl_orbper,pl_tranmid,pl_trandur,pl_orbeccen,pl_orblper from pscomppars where tran_flag=1"


def catalogs():
    raw.mkdir(exist_ok=True)
    q = {"duration35": tap("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", DUR)}
    q["signals.gz"] = (SIG, {})
    q["neaplanets"] = tap(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        "select pl_name,hostname,tic_id,pl_orbper,pl_tranmid,pl_rvamp,pl_orbeccen,tran_flag,discoverymethod from ps where default_flag=1",
    )
    for key, cols in [("count35", COUNT), ("esa35", FIELDS)]:
        q[key] = (
            ESA,
            {
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "MAXREC": 50000,
                "QUERY": f"select {cols} from observations.mv_cheops_obs_fdw",
            },
        )
    get(q)
    lines = (raw / "esa35").read_text().splitlines()
    assert (
        sha256("\n".join(sorted(lines)).encode()).hexdigest()
        == "09f95afa757158c8c36d933c5c7b79f0c033df24f1cb3e36f22fdc3443c3d17c"
    )
    vis = pd.read_csv(raw / "esa35")
    assert len(vis) == vis.obs_id.nunique() == pd.read_csv(raw / "count35").n[0] == 2938
    catalogs = [ROOT / "data" / "exofop.csv", raw / "signals.gz"]
    assert all(
        sha256(path.read_bytes()).hexdigest() == H[path.name] for path in catalogs
    )
    x, sg = [pd.read_csv(path, low_memory=False) for path in catalogs]
    ns = pd.read_csv(raw / "neaplanets")
    ns["tic"] = pd.to_numeric(ns.tic_id.str.extract(r"TIC\s*(\d+)")[0], errors="coerce")
    assert len(ns) > 6000 and len(ns[ns.tic == 164767175]) >= 2
    return x, ns, sg, vis


def inventory():
    x, ns, sg, vis = catalogs()
    targets = x.drop_duplicates("TIC ID")
    a = SkyCoord(targets.RA, targets.Dec, unit=("hourangle", "deg"))
    b = SkyCoord(vis.ra_deg, vis.dec_deg, unit="deg")
    idx, dist, _ = b.match_to_catalog_sky(a)
    assert b.match_to_catalog_sky(a, nthneighbor=2)[1].arcsec.min() > 6
    vis["tic"] = targets.iloc[idx]["TIC ID"].to_numpy()
    vis["sep"] = dist.arcsec
    v = vis.loc[vis.sep < 6].copy().sort_values("obs_id")
    assert len(v) == 1061 and v.tic.nunique() == 180 and not (v.tic == 124573851).any()
    assert set(v[v.tic == 164767175].obs_id) == set(
        pd.read_csv(BASE / "cheops_epochs.csv").obs_id
    )
    for k, col in [("left", "v_start_u"), ("right", "v_stop_u")]:
        v[k] = Time(v[col].tolist(), format="isot", scale="utc").tdb.jd - 2457000
    prior = pd.read_csv(BASE / "legacy34_balance.csv")

    def prediction(sig, group):
        p, e, h = sig.period, sig.t0, sig.duration_h
        u = v[v.tic == sig.tic]
        mid = (u.left + u.right) / 2
        center = e + np.rint((mid - e) / p) * p
        hits = (
            (u.left - h / 48 - 0.008 < center) & (center < u.right + h / 48 + 0.008)
        ).sum()
        return {
            "tic": int(sig.tic),
            "target": u.targname.iloc[0] if len(u) else "",
            "group": group,
            "p": p,
            "t0": e,
            "h": h,
            "ppm": sig.depth * 1e6,
            "visits": len(u),
            "potential": hits,
        }

    rows = []
    for r in prior.itertuples():
        g = sg[(sg.tic == r.tic) & (abs(sg.period - r.period) < 1e-7)]
        assert len(g) == 1
        rows.append(prediction(g.iloc[0], "velocity"))
    for tic in sorted(v.tic.unique()):
        known = (
            x.loc[x["TIC ID"] == tic, "Period (days)"].dropna().tolist()
            + ns.loc[ns.tic == tic, "pl_orbper"].dropna().tolist()
        )
        for sig in candidates(sg[sg.tic == tic], known).itertuples():
            if not ((prior.tic == tic) & (abs(prior.period - sig.period) < 1e-7)).any():
                rows.append(prediction(sig, "extension"))
    predictions = (
        pd.DataFrame(rows).sort_values(["group", "tic", "p"]).reset_index(drop=True)
    )
    assert len(predictions) == 140 and not predictions.duplicated(["tic", "p"]).any()
    assert (predictions.potential > 0).sum() == 62
    predictions.to_csv("coverage35_inventory.csv", index=False, float_format="%.14g")
    tests = predictions[(predictions.potential > 0) & (predictions.tic != HD)]
    selected = v[v.tic.isin(tests.tic)].copy()
    selected["file"] = "ch" + selected.obs_id.astype(str) + ".fits"
    pins = pd.read_csv(Path(__file__).with_name("coverage35.tsv"), sep="\t")
    assert set(pins.file) == set(selected.file) and len(pins) == len(selected) == 294
    inputs = selected.rename(columns={"sci_cor_lc_opt_link": "url"}).merge(
        pins, validate="one_to_one"
    )
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(check, inputs.to_dict("records")))
    planets = pd.read_csv(raw / "duration35")
    planets["tic"] = pd.to_numeric(
        planets.tic_id.str.extract(r"TIC\s*(\d+)")[0], errors="coerce"
    )
    return tests, inputs, x, planets


def eclipse_windows(x, planets, tic):
    """Mask both ephemerides when sources disagree. Also cover eccentric occultations."""
    for p, e, h in x.loc[
        x["TIC ID"] == tic, ["Period (days)", "Epoch (BJD)", "Duration (hours)"]
    ].to_numpy():
        if p > 0 and np.isfinite(e):
            yield p, e - 2457000, h if h > 0 else 5, 0.5
    for r in planets[planets.tic == tic].itertuples():
        if not (r.pl_orbper > 0 and np.isfinite(r.pl_tranmid)):
            continue
        ecc = r.pl_orbeccen
        offset = 0.5
        if 0 < ecc < 1 and np.isfinite(r.pl_orblper):
            f = np.array([np.pi / 2, 3 * np.pi / 2]) - np.deg2rad(r.pl_orblper)
            E = 2 * np.arctan2(
                np.sqrt(1 - ecc) * np.sin(f / 2), np.sqrt(1 + ecc) * np.cos(f / 2)
            )
            offset = (np.diff(E - ecc * np.sin(E))[0] / (2 * np.pi)) % 1
        yield (
            r.pl_orbper,
            r.pl_tranmid - 2457000,
            r.pl_trandur if r.pl_trandur > 0 else 5,
            offset,
        )


def lightcurve(row, windows):
    d, h = fits.getdata(raw / row.file, 1, header=True)
    assert h["OBSID"] == row.obs_id and h["TARGNAME"] == row.targname
    assert abs(h["RA_TARG"] - row.ra_deg) + abs(h["DEC_TARG"] - row.dec_deg) < 1e-6
    assert h["TIMESYS"] == "TT" and "barycentric" in h.comments["TTYPE3"]
    t = d["BJD_TIME"].astype(float) - 2457000
    assert np.all(np.diff(t) > 0) and np.max(abs(t + 56999.5 - d["MJD_TIME"])) < 0.008
    assert t[0] > row.left - 0.008 and t[-1] < row.right + 0.008
    y, err, r, bg = [
        d[k].astype(float) for k in ["FLUX", "FLUXERR", "ROLL_ANGLE", "BACKGROUND"]
    ]
    good = (
        (d["STATUS"] == 0)
        & (d["EVENT"] == 0)
        & (y > 0)
        & (err > 0)
        & np.isfinite(y + err + r + bg)
    )
    keep = good.copy()
    for p, e, duration, offset in windows:
        for phi in [0, offset]:
            keep &= (
                np.abs((t - e - p * phi + p / 2) % p - p / 2) * 24 > duration / 2 + 0.4
            )
    return (
        t,
        good,
        keep,
        (t[0], t[keep], y[keep], err[keep], np.deg2rad(r[keep]), bg[keep]),
    )
