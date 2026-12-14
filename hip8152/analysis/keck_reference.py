"""Test for a shared Keck velocity offset using other stars from TKS XX."""

import csv
import hashlib
from concurrent.futures import ThreadPoolExecutor
from io import StringIO

import numpy as np
import pandas as pd
import requests
from join import esps
from retrieve import raw, retrieve
from rv import fit, orbits, table

URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
DIGEST = "b503603fc61ad41e2703d25e8cac0cd40fe5771cda968171099395653dd299de"


def payload(text):
    body = text[text.index("\nTKS\t") + 1 :]
    if hashlib.sha256(body.encode()).hexdigest() != DIGEST:
        raise ValueError("TKS table changed")
    return body


def fetch():
    raw.mkdir(exist_ok=True)
    if not (raw / "tksU").exists():
        r = requests.get(
            URL,
            params={"-source": "J/ApJS/272/32/tksxxrvs", "-out.max": "unlimited"},
            timeout=150,
            auth=lambda r: r,
        )
        r.raise_for_status()
        payload(r.content.decode())
        (raw / "tksU").write_bytes(r.content)
    with open("sources.tsv") as f, ThreadPoolExecutor(3) as pool:
        jobs = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["file"].endswith(".head") or r["file"] == "polrv"
        ]
        list(pool.map(retrieve, jobs))


def load():
    s = payload((raw / "tksU").read_text())
    a = pd.read_csv(StringIO(s), sep="\t", skiprows=[1, 2], comment="#")
    for c in ["TKS", "Inst", "Date"]:
        a[c] = a[c].str.strip()
    for k in ["RVel", "e_RVel", "BJD"]:
        a[k] = pd.to_numeric(a[k], errors="coerce")
    assert len(a) == 9204 and a[a.TKS == "HIP8152"].Inst.eq("HIRES").all()
    d = a.dropna(subset=["RVel", "e_RVel", "BJD"]).query("Inst=='HIRES'").copy()
    dates = pd.to_datetime(d.Date, format="mixed", utc=True)
    assert dates.dt.hour.between(4, 16).all() and len(d) == 4739
    d["date"] = dates.dt.strftime("%Y-%m-%d")
    target = d[d.TKS == "HIP8152"].sort_values("BJD")
    assert len(target) == 94 and target.date.is_unique
    fields = ["BJD", "RVel", "e_RVel"]
    np.testing.assert_allclose(
        target[fields], table().sort_values("BJD")[fields], rtol=0, atol=1e-8
    )
    panel = d[d.TKS != "HIP8152"].pivot_table(
        index="date", columns="TKS", values="RVel", aggfunc="median"
    )
    return target, panel


def center(panel, limit):
    s = 1.4826 * (panel - panel.median()).abs().median()
    r = panel.loc[:, (panel.count() >= 20) & (s <= limit)].copy()
    # Exclude the held-out date from its own stellar baseline.
    for name in r:
        x = r[name].dropna()
        a = np.tile(x.to_numpy(), (len(x), 1))
        np.fill_diagonal(a, np.nan)
        r.loc[x.index, name] = x - np.nanmedian(a, axis=1)
    return r


def validate(r, limit):
    # Interleave sorted names. Neither half contributes to the other.
    a, b = r.iloc[:, ::2], r.iloc[:, 1::2]
    keep = (r.count(axis=1) >= 5) & (a.count(axis=1) >= 2) & (b.count(axis=1) >= 2)
    x, y = [s.loc[keep].median(axis=1).to_numpy() for s in [a, b]]
    corr = np.corrcoef(x, y)[0, 1]
    rng = np.random.default_rng(8152)
    # With fixed norms a centered dot product gives the same ordering as Pearson r.
    x, y = x - x.mean(), y - y.mean()
    draws = 10000
    score = x @ y
    above = sum((x @ rng.permutation(y)) >= score for _ in range(draws))
    tail = (1 + above) / (1 + draws)
    ratios = []
    for star in r:
        p = r.drop(columns=star)
        valid = r[star].notna() & (p.count(axis=1) >= 5)
        if valid.sum() < 10:
            continue
        raw_vel = r.loc[valid, star].to_numpy()
        corrected = raw_vel - p.loc[valid].median(axis=1).to_numpy()
        ratios.append(np.std(corrected) / np.std(raw_vel))
    return {
        "limit_ms": limit,
        "stars": r.shape[1],
        "nights": keep.sum(),
        "correlation": corr,
        "permutations": draws,
        "tail": tail,
        "heldout": len(ratios),
        "improved": sum(q < 1 for q in ratios),
        "median_sd_ratio": np.median(ratios),
        "passes": bool(corr > 0 and tail < 0.01 and np.median(ratios) < 1),
    }


def ref_bootstrap(ref):
    rng = np.random.default_rng(8152)
    a = ref.to_numpy()
    indices = rng.integers(0, a.shape[1], (2000, a.shape[1]))
    # One draw per whole star. Keep only replicates with a reference on every matched date.
    valid = (np.isfinite(a[:, indices])).any(axis=2).all(axis=0)
    return np.nanmedian(a[:, indices[valid]], axis=2)


def projection(d, weight):
    t = d.BJD.to_numpy() - 2457000
    offs = pd.get_dummies(d.Inst, dtype=float).to_numpy()
    design = np.column_stack(
        [offs, *[-np.sin(2 * np.pi * (t - e) / p) for p, e in orbits]]
    )
    return np.linalg.solve((design.T * weight) @ design, design.T * weight)[-1]


def compare(target, r, limit, eso):
    ref = r.reindex(target.date)
    mask = (ref.count(axis=1) >= 5).to_numpy()
    ref = ref[mask]
    part = target[mask]
    control = ref.median(axis=1).to_numpy()
    draws = ref_bootstrap(ref)
    for instrument, others in [("Keck", eso.iloc[:0]), ("Keck+ESO", eso)]:
        original = pd.concat([part, others], ignore_index=True)
        corrected = original.copy()
        corrected.loc[: len(part) - 1, "RVel"] -= control
        b, se, _, weight = fit(original, output=False)
        alt, err, *_ = fit(corrected, output=False)
        op = projection(original, weight)[: len(part)]
        boot = op @ draws
        yield {
            "limit_ms": limit,
            "sample": instrument,
            "visits": len(original),
            "matched": len(part),
            "median_stars": np.median(ref.count(axis=1)),
            "original_ms": b[-1],
            "original_se": se[-1],
            "reference_ms": op @ control,
            "corrected_fixed_weight_ms": b[-1] - op @ control,
            "corrected_ms": alt[-1],
            "corrected_se": err[-1],
            "bootstrap_draws": len(boot),
            "reference_boot_sd_ms": np.std(boot, ddof=1),
        }


def run():
    target, panel = load()
    eso = esps()
    assert len(eso) == 26
    checks = []
    trials = []
    for limit in [10, 5]:
        r = center(panel, limit)
        checks.append(validate(r, limit))
        trials.extend(compare(target, r, limit, eso))
    for key, records in [("stars", checks), ("fit", trials)]:
        d = pd.DataFrame(records)
        print(d.round(5).to_string(index=False))
        d.to_csv("keck_reference_" + key + ".csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    fetch()
    run()
