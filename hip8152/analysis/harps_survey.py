"""Match the 2020 HARPS survey to frozen public transit times without retuning."""

import hashlib
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from survey_inputs import VIZ, get, load, near, raw, read
from survey_test import test

BASE = "J/A+A/636/A74/"
SPEC = {
    "harpslist": (
        "list",
        10000,
        "Name,Nrv,RAJ2000,DEJ2000",
        "5ebf0e2c48ba16cd8b225458842f9e5423bb7216842af45aef64a3b9142048e9",
    ),
    "harps_full": (
        "rvbank",
        500000,
        "Name,BJD,DRVmlcnzp,e_DRVmlcnzp,Flag",
        "9d240467e65269f022a74816c35c57fd37eb73c16774e88e5d1f82e99d44d484",
    ),
}


def acquire():
    load()
    get(
        {
            name: (VIZ, {"-source": BASE + tab, "-out.max": n, "-out": out})
            for name, (tab, n, out, _) in SPEC.items()
        }
    )


def table(key):
    body = "\n".join(
        line
        for line in (raw / key).read_text().splitlines()
        if line and not line.startswith("#")
    )
    # VizieR can return the same rows in different orders. Preserve duplicates.
    assert (
        hashlib.sha256("\n".join(sorted(body.splitlines())).encode()).hexdigest()
        == SPEC[key][-1]
    )
    out = pd.read_csv(StringIO(body), sep="\t", skiprows=[1, 2])
    out.Name = out.Name.str.strip()
    return out


def inputs():
    h = table("harpslist")
    rv = table("harps_full").rename(
        columns={"DRVmlcnzp": "RVel", "e_DRVmlcnzp": "e_RVel"}
    )
    assert h.Name.nunique() == len(h) == 2912 and len(rv) == 212562
    counts = rv.groupby("Name").size()
    # The I3 display field saturates at 999.
    assert counts.clip(upper=999).equals(h.set_index("Name").Nrv.sort_index())
    for k in ["RVel", "e_RVel", "BJD"]:
        rv[k] = pd.to_numeric(rv[k], errors="coerce")
    good = rv[
        (rv.Flag == 0) & (rv.e_RVel > 0) & np.isfinite(rv.RVel + rv.e_RVel + rv.BJD)
    ].copy()
    # Discard ambiguous repeated timestamps rather than selecting by velocity.
    good = good[~good.duplicated(["Name", "BJD"], keep=False)].copy()
    good["night"] = np.floor(good.BJD).astype(int)
    good["t"] = good.BJD - 2457000
    good["Inst"] = np.where(good.BJD < 2457160, "pre", "post")
    print("Measurements", len(rv), len(good))
    return h, good


def both(info, d, known, draws=100000):
    original = test(info, d, known, draws)
    # Exploratory sensitivity check prompted by extreme unflagged values
    # in the known-planet controls. The primary screen is unchanged.
    groups = d.groupby("Inst").RVel
    dev = abs(d.RVel - groups.transform("median"))
    scale = 1.4826 * dev.groupby(d.Inst).transform("median")
    ok = (dev <= 8 * np.maximum(scale, d.e_RVel)) | (groups.transform("size") < 5)
    clean = d[ok]
    robust = test(info, clean, known, draws) if not ok.all() else original
    return dict(
        **original,
        omitted=int(sum(~ok)),
        clean_nights=robust["nights"],
        clean_ms=robust["K_ms"],
        clean_cluster=robust["cluster_ms"],
        clean_tail=robust["tail"],
    )


def screen():
    h, rv = inputs()
    _, _, _, x, ns, signals = read()
    hosts = x.drop_duplicates("TIC ID")
    a = SkyCoord(h.RAJ2000, h.DEJ2000, unit=("hourangle", "deg"))
    b = SkyCoord(hosts.RA, hosts.Dec, unit=("hourangle", "deg"))
    ids, dist, _ = a.match_to_catalog_sky(b)
    _, others, _ = a.match_to_catalog_sky(b, nthneighbor=2)
    _, reverse, _ = b.match_to_catalog_sky(a, nthneighbor=2)
    rows = []
    tests = []
    controls = []
    for i in np.flatnonzero(dist.arcsec < 6):
        host = h.iloc[i]
        star = hosts.iloc[ids[i]]
        tic = int(star["TIC ID"])
        base = {"tic": tic, "toi": int(star.TOI), "host": host.Name}
        d = rv.loc[rv.Name == host.Name].sort_values("BJD")
        nights = d.night.nunique()
        ambiguous = others.arcsec[i] < 6 or reverse.arcsec[ids[i]] < 6
        catalog = ns.loc[ns.tic == tic].dropna(subset=["pl_orbper"])
        known = catalog.pl_orbper.tolist()
        listed = x.loc[x["TIC ID"] == tic, "Period (days)"].dropna()
        avoid = known + listed.tolist()
        sg = signals[signals.tic == tic]
        ok = sg[
            (sg.n_good_events >= 3)
            & (sg.snr >= 6)
            & (sg.depth > 0)
            & ~sg.toi_alias
            & ~sg.repeat
            & ~sg.rot_alias
            & (sg.max_ses_frac <= 0.5)
        ]
        keep = ok.loc[[not near(p, avoid) for p in ok.period]]
        ready = nights >= 20 and not ambiguous
        rows.append(
            dict(
                **base,
                arcsec=dist.arcsec[i],
                ambiguous=ambiguous,
                visits=len(d),
                nights=nights,
                signals=len(sg),
                quality=len(ok),
                unlisted=len(keep),
                tested=len(keep) if ready else 0,
            )
        )
        if not ready:
            continue
        for v in keep.itertuples():
            inf = dict(
                **base,
                period=v.period,
                epoch=v.t0,
                phot_snr=v.snr,
                events=v.n_good_events,
            )
            tests.append(both(inf, d, known))
        published = catalog.query("tran_flag==1").dropna(subset=["pl_tranmid"])
        for pl in published.itertuples():
            if not near(pl.pl_orbper, listed, False):
                continue
            inf = dict(**base, period=pl.pl_orbper, epoch=pl.pl_tranmid - 2457000)
            controls.append(
                both(
                    inf,
                    d,
                    [p for p in known if not near(p, [pl.pl_orbper], False)],
                    draws=20000,
                )
            )
    census = pd.DataFrame(rows)
    candidates = pd.DataFrame(tests)
    prev = pd.read_csv(
        Path(__file__).resolve().parents[1] / "measurements/tks_screen.csv"
    )
    candidates["family"] = len(candidates) + len(prev)
    candidates["adjusted"] = np.minimum(1.0, candidates["family"] * candidates["tail"])
    candidates["flag"] = (
        (candidates.adjusted < 0.01)
        & (candidates.K_ms > 0)
        & (candidates.leave_min > 0)
    )
    return census, candidates, pd.DataFrame(controls)


if __name__ == "__main__":
    acquire()
    hosts, candidates, controls = screen()
    print(
        hosts[["ambiguous", "visits", "signals", "quality", "unlisted", "tested"]].sum()
    )
    print(candidates.nsmallest(5, "tail").round(4).to_string(index=False))
    print(
        "controls", len(controls), sum(controls.K_ms > 0), sum(controls["tail"] < 0.01)
    )
    for key, frame in [
        ("hosts", hosts),
        ("screen", candidates),
        ("controls", controls),
    ]:
        frame.to_csv("harps_" + key + ".csv", index=False, float_format="%.12g")
