"""Gaia comparison stars in simultaneous scans. Positive values are dimmings."""

import numpy as np
import pandas as pd
from independent_flux import E, H, P, btjd, gaia, hip, phase

from gaia_field_fetch import FILE, HOST, STARS


def crossings():
    d = pd.read_parquet(FILE)
    d[["g_flux", "g_flux_error"]] = d[["g_flux", "g_flux_error"]].astype(float)
    d = d.sort_values(["source_id", "visit", "obmt"])
    # Keep the first identifier for scan metadata. Duplicates share the same
    # detector crossing and receive no statistical gain from averaging.
    obs = d.groupby(["source_id", "visit"], as_index=False).agg(
        flux=("g_flux", "mean"),
        err=("g_flux_error", "max"),
        epoch=("g_obs_time", "mean"),
        id=("transit_id", "first"),
        mag=("g_mag", "median"),
        row=("row", "first"),
        flag=("transit_acq_flags", "first"),
        fov=("fov", "first"),
        n=("source_id", "size"),
    )
    v = obs[obs.source_id == HOST].set_index("visit").sort_index()
    ast = gaia("ast").set_index("transit_id").loc[v.id]
    assert v.n.sum() == 66 and len(v) == 63 and ast.index.is_unique
    v["gate"] = [int(np.median(g[1:])) for g in ast.gates]
    v["theta"] = [
        np.deg2rad(np.nanmedian(g[1:])) if np.isfinite(g[1:]).any() else np.nan
        for g in ast.scan_pos_angle
    ]
    v["t"] = btjd(v.epoch, "TCB")
    v["group"] = np.cumsum(np.r_[0, np.diff(v.t) > 1])
    v["dt"] = phase(v.t, P, E)
    v["inside"] = abs(v.dt) < H / 2
    v["mask"] = False
    for k in ["b", "c"]:
        p, e, h = hip[k]
        v["mask"] |= abs(phase(v.t, p, e)) <= h / 2 + 0.25
    held = v.loc[abs(v.dt) < 4, "group"].unique()
    blocks = np.setdiff1d(v.group, held)
    v["split"] = np.where(
        v.group.isin(held),
        "candidate",
        np.where(v.group.isin(blocks[::3]), "validate", "train"),
    )
    return obs, v


def prepare(obs, v):
    o = obs.join(
        v[["group", "split", "mask", "inside", "row", "flag"]],
        on="visit",
        rsuffix="_host",
    )
    o = o[~o["mask"]].copy()
    t = o[o.split == "train"].groupby("source_id")
    base = t.agg(base=("flux", "median"), g=("mag", "median"), count=("flux", "size"))
    base = base[base["count"] >= 8]
    base["bin"] = pd.cut(
        base.g, [9, 13, 17, 20.5], labels=["bright", "mid", "faint"], right=False
    )
    base = base[base.bin.notna()]
    o = o.join(base, on="source_id", how="inner")
    o["depth"] = (1 - o.flux / o.base) * 1e6
    o["sig"] = o.err / o.base * 1e6
    tr = o[o.split == "train"]
    scatter = 1.4826 * tr.depth.abs().groupby(tr.source_id).median()
    base["scatter"] = scatter
    is_target = base.index.isin(STARS)
    assert is_target.sum() == 4
    # Split by star, using the source identifier alone. Derive cutoffs
    # exclusively on the reference subset, never on a held-out star or date.
    validation = (base.index.to_numpy() // 128) % 3 == 0
    pool = base[~is_target & ~validation]
    limits = pool.groupby("bin", observed=True).scatter.quantile(0.75)
    base["role"] = np.where(
        is_target, "target", np.where(validation, "check", "reference")
    )
    base = base[(base.scatter <= base.bin.map(limits).astype(float)) | is_target]
    o = o.join(base[["role", "scatter"]], on="source_id", how="inner")
    return o


def calibrate(o):
    refs = o[o.role == "reference"]
    left = o[o.role != "reference"].copy()
    for label, variables in [
        ("field", []),
        ("row_corr", ["row"]),
        ("flag_corr", ["flag"]),
    ]:
        # Match each held-out object to the references it actually shared.
        keys = ["bin", "visit", *variables]
        z = refs.groupby(keys, observed=True).depth.agg(["median", "size"])
        if label == "field":
            # Nominal standard error of an independent median. Does not
            # account for a shared calibration error in a crossing.
            residual = refs.depth - refs.groupby(keys, observed=True).depth.transform(
                "median"
            )
            spread = (
                refs.assign(delta=residual.abs())
                .groupby(keys, observed=True)
                .delta.median()
                * 1.4826
            )
            z["field_error"] = np.sqrt(np.pi / 2) * spread / np.sqrt(z["size"])
        z.loc[z["size"] < 5, "median"] = np.nan
        left = left.join(
            z.rename(columns={"median": label, "size": label + "_n"}), on=keys
        )
    return left


def metric(a):
    # Compare like-for-like selections. Clip symmetric extremes at five
    # training MADs. Combine squared errors at the scan-group level.
    raw = a.depth.to_numpy()
    adj = raw - a.field.to_numpy()
    limit = 5 * a.scatter.to_numpy()
    raw2 = np.minimum(raw**2, limit**2)
    adj2 = np.minimum(adj**2, limit**2)
    stats = (
        pd.DataFrame({"block": a.group, "before": raw2, "after": adj2})
        .groupby("block")
        .mean()
    )
    n = len(stats)
    result = {"n_stars": a.source_id.nunique(), "n_test": len(a), "groups": n}
    if n == 0:
        return result | {"improved": False}
    idx = np.random.default_rng(8152).integers(n, size=(10000, n))
    gain = 1 - np.sqrt(
        stats.after.to_numpy()[idx].sum(axis=1)
        / stats.before.to_numpy()[idx].sum(axis=1)
    )
    low = np.quantile(gain, 0.025)
    before, after = np.sqrt(stats.mean())
    r0, r1 = np.median(abs(raw)), np.median(abs(adj))
    return result | {
        "median_before": r0,
        "median_after": r1,
        "rms_before": before,
        "rms_after": after,
        "lower_gain": low,
        "improved": n >= 8 and low > 0 and r1 < r0 and after < before,
    }


def validation(o, a):
    rows = []
    for name, x in o.groupby("bin", observed=True):
        refs = x[x.role == "reference"]
        t = a[(a.bin == name) & (a.split == "validate") & a.field.notna()]
        counts = {"sample": name, "reference_stars": refs.source_id.nunique()}
        rows.append(counts | {"set": "held stars"} | metric(t[t.role == "check"]))
        for sid, v in t[t.role == "target"].groupby("source_id"):
            rows.append(counts | {"set": str(STARS[sid])} | metric(v))
    return pd.DataFrame(rows)
