"""Independent historical velocities against the frozen planet predictions."""

import hashlib
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from survey_inputs import VIZ, get, load, near, raw, read
from survey_test import test

BASE = Path(__file__).resolve().parents[1] / "measurements"
SOURCES = {
    "cls34": (
        "J/ApJS/255/8/table2",
        719,
        "060783adee43a0320214848d5ee80ee454e9856eadc3178fc28bcb775356eb90",
    ),
    "cls34rv": (
        "J/ApJS/255/8/table6",
        104720,
        "9873d2cc822feb85005b3f2f99df98f73a13dd23e5bd4c5defbb44e3fb0c3184",
    ),
    "tal34": (
        "J/MNRAS/484/L8/stars",
        1699,
        "91f53be0548259e67487229cd4ef0150c12d5df3d9156c1d495631479e828920",
    ),
    "tal34rv": (
        "J/MNRAS/484/L8/table1",
        64480,
        "3e4c9d7906c55f58d43929348d79f45526b8adc8e25df227fde5bd113d5a1d0f",
    ),
}


def acquire():
    load()
    get(
        {
            k: (VIZ, {"-source": u, "-out.max": 200000})
            for k, (u, _, _) in SOURCES.items()
        }
    )


def table(key):
    cols = [
        line
        for line in (raw / key).read_text().splitlines()
        if line and not line.startswith("#")
    ]
    _, n, digest = SOURCES[key]
    assert hashlib.sha256("\n".join(sorted(cols)).encode()).hexdigest() == digest
    name = "CPS" if key.startswith("cls") else "Name"
    a = pd.read_csv(
        StringIO("\n".join(cols)),
        sep="\t",
        skiprows=[1, 2],
        dtype={name: str},
        low_memory=False,
    )
    assert len(a) == n
    a["host"] = a[name].str.strip()
    return a


def datasets(tag):
    h = table(tag)
    assert h.host.is_unique
    rv = table(tag + "rv")
    if tag == "cls34":
        h["n"] = h.NRV
        coord = SkyCoord(h._RA, h._DE, unit="deg")
        rv["Inst"] = rv.Inst.str.strip()
        assert set(rv.Inst) == {"apf", "lick", "j", "k"}
    else:
        h = h[h.RAJ2000.str.strip() != ""].copy()
        assert len(h) == 1672
        h["n"] = h.Nobs
        coord = SkyCoord(h.RAJ2000, h.DEJ2000, unit=("hourangle", "deg"))
        rv = rv.rename(columns={"RVcor": "RVel", "e_RVcor": "e_RVel"})
        # The two HIRES detector eras have different velocity zero points.
        rv["Inst"] = np.where(rv.BJD < 2453234, "k", "j")
    rv["night"] = np.floor(rv.BJD + 0.5).astype(int)
    rv["t"] = rv.BJD - 2457000
    return h, coord, rv


def candidates(sg, known):
    good = sg[
        (sg.n_good_events >= 3)
        & (sg.snr >= 6)
        & (sg.depth > 0)
        & ~sg.toi_alias
        & ~sg.repeat
        & ~sg.rot_alias
        & (sg.max_ses_frac <= 0.5)
    ]
    return good.loc[[not near(p, known) for p in good.period]]


def quiet(d, transits):
    use = np.ones(len(d), bool)
    for p, e, h in (
        transits[["Period (days)", "Epoch (BJD)", "Duration (hours)"]]
        .dropna()
        .to_numpy()
    ):
        if p > 0 and h > 0:
            dt = abs((d.BJD.to_numpy() - e + p / 2) % p - p / 2) * 24
            use &= dt > h / 2 + 0.5
    return d[use].copy()


def compare(d, other):
    # Upper diagnostic for possible repeated Keck exposures. Neither
    # velocities nor formal errors enter this comparison.
    t = d.loc[d.Inst.isin(["j", "k"]), "BJD"].to_numpy()
    u = other.BJD.to_numpy()
    delta = abs(t[:, None] - u) * 86400
    return sum(delta.min(axis=0) < 120) if len(t) > 0 else 0


def evaluate(info, d, known, tois):
    result = test(info, d, known)
    q = quiet(d, tois)
    clean = test(info, q, known) if q.night.nunique() >= 20 else {}
    # Period change accumulating 45 degrees at the most distant exposure.
    # This is a sensitivity, not an estimated period uncertainty.
    base = max(abs(d.t - info["epoch"]))
    drift = info["period"] ** 2 / (8 * base) * 86400
    result.update(
        kept=len(q),
        quiet_K=clean.get("K_ms"),
        quiet_err=clean.get("cluster_ms"),
        quiet_tail=clean.get("tail"),
        baseline_days=base,
        period_45deg_s=drift,
    )
    return result


def screen():
    _, _, _, x, planets, peaks = read()
    hosts = x.drop_duplicates("TIC ID")
    pos = SkyCoord(hosts.RA, hosts.Dec, unit=("hourangle", "deg"))
    rows, results, controls = [], [], []
    first = {}
    for tag in ["cls34", "tal34"]:
        stars, coord, vel = datasets(tag)
        ids, dist, _ = coord.match_to_catalog_sky(pos)
        _, second, _ = coord.match_to_catalog_sky(pos, nthneighbor=2)
        _, back, _ = pos.match_to_catalog_sky(coord, nthneighbor=2)
        for idx in np.where(dist.arcsec < 6)[0]:
            star = stars.iloc[idx]
            item = hosts.iloc[ids[idx]]
            tic = int(item["TIC ID"])
            info = {"survey": tag, "tic": tic, "toi": int(item.TOI), "host": star.host}
            d = vel[vel.host == star.host].sort_values("BJD").copy()
            assert len(d) == star.n and not d.BJD.duplicated().any()
            assert (d.e_RVel > 0).all() and np.isfinite(d.RVel + d.e_RVel + d.BJD).all()
            nights = d.night.nunique()
            valid = (
                second.arcsec[idx] >= 6 and back.arcsec[ids[idx]] >= 6 and nights >= 20
            )
            catalog = planets[planets.tic == tic].dropna(subset=["pl_orbper"])
            known = catalog.pl_orbper.tolist()
            tois = x[x["TIC ID"] == tic]
            listed = tois["Period (days)"].dropna().tolist()
            sg = peaks[peaks.tic == tic]
            choices = candidates(sg, known + listed)
            primary = valid and tic not in first
            overlap = compare(first[tic], d) if tic in first else 0
            rows.append(
                dict(
                    **info,
                    arcsec=dist.arcsec[idx],
                    nights=nights,
                    visits=len(d),
                    predictions=len(sg),
                    unlisted=len(choices),
                    eligible=valid,
                    primary=primary,
                    close_keck_times=overlap,
                )
            )
            if not valid:
                continue
            if primary:
                first[tic] = d
            for pred in choices.itertuples():
                case = dict(
                    **info,
                    primary=primary,
                    period=pred.period,
                    epoch=pred.t0,
                    phot_snr=pred.snr,
                    events=pred.n_good_events,
                )
                results.append(evaluate(case, d, known, tois))
            if not primary:
                continue
            for pl in (
                catalog.query("tran_flag==1").dropna(subset=["pl_tranmid"]).itertuples()
            ):
                if near(pl.pl_orbper, listed, False):
                    case = dict(
                        **info, period=pl.pl_orbper, epoch=pl.pl_tranmid - 2457000
                    )
                    others = [p for p in known if not near(p, [pl.pl_orbper], False)]
                    controls.append(evaluate(case, d, others, tois))
    survey = pd.DataFrame(results)
    prev = sum(len(pd.read_csv(BASE / f"{k}_screen.csv")) for k in ["tks", "harps"])
    family = prev + sum(survey.primary)
    survey["family"] = family
    survey["adjusted"] = np.where(
        survey.primary, np.minimum(1, family * survey["tail"]), np.nan
    )
    survey["flag"] = (
        survey.primary
        & (survey.adjusted < 0.01)
        & (survey.K_ms > 0)
        & (survey.leave_min > 0)
    )
    return pd.DataFrame(rows), survey, pd.DataFrame(controls)


if __name__ == "__main__":
    acquire()
    for tag, d in zip(["hosts", "screen", "controls"], screen()):
        print(tag, len(d))
        if tag != "hosts":
            print(
                d[
                    [
                        "survey",
                        "host",
                        "period",
                        "K_ms",
                        "cluster_ms",
                        "tail",
                        "quiet_K",
                        "quiet_tail",
                        "period_45deg_s",
                    ]
                ]
                .round(5)
                .to_string(index=False)
            )
        d.to_csv("legacy34_" + tag + ".csv", index=False, float_format="%.12g")
