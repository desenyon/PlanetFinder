"""Determine the TESS prediction family from ESO science pointings, then request DACE exposures."""

import pandas as pd
from astropy.coordinates import SkyCoord
from coverage35_inputs import BASE, candidates, catalogs, raw
from spacecraft_fetch import ESO, get, tap
from spectroscopy37 import analyze
from spectroscopy37_inputs import observe


def select():
    x, ns, sg, _ = catalogs()
    stars = x.drop_duplicates("TIC ID")
    a = SkyCoord(stars.RA, stars.Dec, unit=("hourangle", "deg"))
    matched = []
    for ins in ["HARPS", "ESPRESSO"]:
        query = f"select top 50000 object,avg(ra) as ra,avg(dec) as dec,count(*) as n,min(mjd_obs) as first_mjd,max(mjd_obs) as last_mjd from dbo.raw where instrument='{ins}' and dp_cat='SCIENCE' and ra is not null and dec is not null group by object"
        key = "eso38" + ins
        get({key: tap(ESO, query)})
        h = pd.read_csv(raw / key)
        assert len(h) < 50000
        h = h.loc[h.ra.between(0, 360) & h.dec.between(-90, 90)].copy()
        pos = SkyCoord(h.ra, h.dec, unit="deg")
        idx, d, _ = pos.match_to_catalog_sky(a)
        h["tic"] = stars.iloc[idx]["TIC ID"].to_numpy()
        h["ins"] = ins
        sub = h[
            (d.arcsec < 12)
            & (pos.match_to_catalog_sky(a, nthneighbor=2)[1].arcsec > 12)
        ]
        matched.append(sub)
    m = pd.concat(matched)
    old = set(pd.read_csv(BASE / "spec37_inventory.csv").tic)
    trials = []
    for tic, g in m.groupby("tic"):
        if tic in old or g.n.sum() < 20 or g.last_mjd.max() - g.first_mjd.min() <= 30:
            continue
        ps = (
            ns.loc[ns.tic == tic, "pl_orbper"].dropna().tolist()
            + x.loc[x["TIC ID"] == tic, "Period (days)"].dropna().tolist()
        )
        targets = candidates(sg[sg.tic == tic], ps).copy()
        targets["ins"] = "+".join(sorted(g.ins.unique()))
        targets["indexed"] = g.n.sum()
        trials.append(targets)
    predictions = pd.concat(trials).sort_values(["tic", "period"])
    assert len(predictions) == 170 and predictions.tic.nunique() == 128
    predictions[
        ["tic", "period", "t0", "duration_h", "depth", "snr", "ins", "indexed"]
    ].to_csv("spec38_predictions.csv", index=False, float_format="%.13g")
    return observe(predictions, x, ns, "spec38")


if __name__ == "__main__":
    analyze(select(), "spec38", 312)
