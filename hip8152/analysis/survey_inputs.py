"""Join a frozen transit search to all public TKS XX observations, by ID and sky."""

import hashlib
from io import StringIO
from pathlib import Path

import pandas as pd
from astropy.coordinates import SkyCoord
from spacecraft_fetch import get, raw, tap

ROOT = Path(__file__).resolve().parents[2]
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CAT = "J/ApJS/272/32/"
REV = "e2eee928fd621f75c1621f6b4206d34bb222ae59"
SIG = f"https://raw.githubusercontent.com/eumemic/exoplanets/{REV}/results_public/all_signals_toi_hosts.csv.gz"
H = {
    "signals.gz": "d03ba7b19dfb2311913b7469fe59de1a0b056d15dc89d4c9cb3bc41dc735c479",
    "exofop.csv": "842b02284f3daedc9e35157083d67fcacf04074a0978dd81ea91f8e7da95e772",
    "tks_stars": "fd87bcd5d69cd0675ae85927a58618f14b7adc374159f318508022d9d81621d2",
    "TKS": "d2ec2c4e2ac1c952f27eab26c8fd607466a96610e9960ba754b952488dfd70e4",
    "tks_table6": "610e74be7e283137d15af3eee9b590308e60cd7248698fedfb9a0b8c5a67d5c1",
}


def load():
    raw.mkdir(exist_ok=True)
    q = {
        "signals.gz": (SIG, {}),
        "neaplanets": tap(
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            "select pl_name,hostname,tic_id,pl_orbper,pl_tranmid,pl_rvamp,pl_orbeccen,tran_flag,discoverymethod from ps where default_flag=1",
        ),
    }
    for k, cat in [
        ("tks_stars", "stars"),
        ("TKS", "tksxxrvs"),
        ("tks_table6", "table6"),
    ]:
        q[k] = (VIZ, {"-source": CAT + cat, "-out.max": 40000 if k == "TKS" else 1000})
    get(q)


def viz(name):
    body = "\n".join(
        l for l in (raw / name).read_text().splitlines() if l and not l.startswith("#")
    )
    if hashlib.sha256(body.encode()).hexdigest() != H[name]:
        raise ValueError(f"Check changed catalog {name}")
    a = pd.read_csv(StringIO(body), sep="\t", skiprows=[1, 2])
    a["TKS"] = a["TKS"].str.strip()
    return a


def read():
    stars, rv, co = [viz(k) for k in ("tks_stars", "TKS", "tks_table6")]
    for path in [ROOT / "data" / "exofop.csv", raw / "signals.gz"]:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == H[path.name]
    x = pd.read_csv(ROOT / "data" / "exofop.csv", low_memory=False)
    x["toi"] = x["TOI"].astype(int)
    assert x.groupby("toi")["TIC ID"].nunique().max() == 1
    a = stars.merge(
        x.drop_duplicates("toi")[["TIC ID", "RA", "Dec", "toi"]],
        left_on="TOI",
        right_on="toi",
        validate="one_to_one",
    )
    assert len(a) == len(stars) == 86 and a["TIC ID"].is_unique
    a["arcsec"] = (
        SkyCoord(a.RA, a.Dec, unit=("hourangle", "deg"))
        .separation(SkyCoord(a._RA, a._DE, unit="deg"))
        .arcsec
    )
    assert a.arcsec.max() < 6
    assert len(rv) == 9204 and rv.groupby("TKS").size().equals(
        a.set_index("TKS").Nrv.sort_index()
    )
    for col in ["BJD", "RVel", "e_RVel", "SHK"]:
        rv[col] = pd.to_numeric(rv[col], errors="coerce")
    rv = rv.dropna(subset=["BJD", "RVel", "e_RVel"])
    assert len(rv) == 9000 and rv.e_RVel.min() > 0
    rv = rv.drop_duplicates(["TKS", "Inst", "Date", "BJD", "RVel", "e_RVel"]).copy()
    assert len(rv) == 8893 and not rv.duplicated(["TKS", "BJD"]).any()
    rv["t"] = rv.BJD - 2457000
    # Hawaii and California sites share a UTC date overnight. Group by UTC date.
    rv["night"] = rv.Date.str[:10]
    ns = pd.read_csv(raw / "neaplanets")
    ns["tic"] = pd.to_numeric(ns.tic_id.str.extract(r"TIC\s*(\d+)")[0], errors="coerce")
    assert len(ns) > 6000 and ns[ns.tic == 164767175].shape[0] >= 2
    co = co[co.m_TOI.str.strip() != ""].copy()
    for key in ["Per", "T0", "K"]:
        co[key] = pd.to_numeric(co[key], errors="coerce")
    return a, rv, co, x, ns, pd.read_csv(raw / "signals.gz")


def near(p, others, harmonics=True):
    ratios = [1, 2, 3, 0.5, 1 / 3] if harmonics else [1]
    return any(abs(p / (o * r) - 1) <= 0.01 for o in others if o > 0 for r in ratios)


def match():
    stars, rv, co, x, ns, signals = read()
    rows = []
    candidates = []
    ctrls = []
    for _, h in stars.iterrows():
        tic = int(h["TIC ID"])
        data = rv[rv.TKS == h.TKS].sort_values("BJD")
        published = co[co.TKS == h.TKS]
        nea = ns[ns.tic == tic]
        listed = x[x["TIC ID"] == tic]
        known = list(published.Per.dropna())
        for p in nea.pl_orbper.dropna():
            if not near(p, known, False):
                known.append(p)
        avoid = (
            known
            + list(nea.pl_orbper.dropna())
            + list(listed["Period (days)"].dropna())
        )
        sig = signals[signals.tic == tic]
        quality = sig[
            (sig.n_good_events >= 3)
            & (sig.snr >= 6)
            & (sig.depth > 0)
            & (~sig.toi_alias)
            & (~sig.repeat)
            & (~sig.rot_alias)
            & (sig.max_ses_frac <= 0.5)
        ]
        good = quality.loc[[not near(p, avoid) for p in quality.period]]
        n = data.night.nunique()
        base = {"tic": tic, "toi": h.TOI, "host": h.TKS}
        rows.append(
            dict(
                **base,
                position_arcsec=h.arcsec,
                unique_rv=len(data),
                nights=n,
                signals=len(sig),
                quality=len(quality),
                unlisted=len(good),
                tested=len(good) if n >= 20 else 0,
            )
        )
        if n < 20:
            continue
        for z in good.itertuples():
            info = dict(
                **base,
                period=z.period,
                epoch=z.t0,
                phot_snr=z.snr,
                events=z.n_good_events,
            )
            candidates.append((info, data, known))
        for z in published.dropna(subset=["Per", "T0"]).itertuples():
            if not near(z.Per, listed["Period (days)"].dropna(), False):
                continue
            info = dict(**base, period=z.Per, epoch=z.T0, reference_ms=z.K)
            ctrls.append(
                (info, data, [p for p in known if not near(p, [z.Per], False)])
            )
    summary = pd.DataFrame(rows)
    print(
        summary[["unique_rv", "signals", "quality", "unlisted", "tested"]]
        .sum()
        .to_string()
    )
    print("hosts with transit list", sum(summary.signals > 0), "controls", len(ctrls))
    return summary, candidates, ctrls


if __name__ == "__main__":
    load()
    summary, candidates, ctrls = match()
    print(pd.DataFrame([row[0] for row in candidates]).to_string(index=False))
