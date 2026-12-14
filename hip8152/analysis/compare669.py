"""Cross-fitted Gaia G comparisons at the predicted TOI-669 c transit."""

from itertools import combinations

import numpy as np
import pandas as pd
from compare669_fetch import FILE, fetch
from gaia669_fetch import HOST, STARS
from independent_flux import btjd
from toi669_inputs import CLOCK, shape
from toi707_events import dt


def observations():
    fetch()
    d = pd.read_parquet(FILE).sort_values(["source_id", "visit", "obmt"])
    d["g_flux"] = d.g_flux.astype(float)
    obs = d.groupby(["source_id", "visit"], as_index=False).agg(
        flux=("g_flux", "mean"),
        mag=("g_mag", "median"),
        epoch=("g_obs_time", "mean"),
        row=("row", "first"),
        flag=("transit_acq_flags", "first"),
        fov=("fov", "first"),
        n=("transit_id", "size"),
    )
    target = obs[obs.source_id == HOST].copy().set_index("visit")
    assert len(target) == 59 and target.n.sum() == 60
    target["t"] = btjd(target.epoch, "TCB")
    target["group"] = np.cumsum(np.r_[0, np.diff(target.t) > 1])
    target["hit"] = shape(target.t, CLOCK["c"]) > 0
    target["masked"] = abs(dt(target.t, CLOCK["b"])) < CLOCK["b"][2] / 2 + 0.4
    target["event"] = target.group.isin(target.loc[target.hit, "group"])
    assert target.hit.sum() == 2 and target.event.sum() == 2
    assert obs.fov.eq(obs.visit.map(target.fov)).all()
    # Retain all observations for each potentially bright star. Final magnitude
    # and stability selection are recomputed on the training data for each group.
    ranges = obs.groupby("source_id").mag.agg(["min", "max"])
    ids = ranges.index[(ranges["min"] <= 13) & (ranges["max"] >= 9)]
    sample = obs[obs.source_id.isin(ids)].join(
        target[["group", "hit", "event", "masked"]], on="visit"
    )
    return sample[~sample.masked].copy(), target


def heldout(obs, group):
    train = obs[(obs.group != group) & (~obs.event)]
    tr = train.groupby("source_id")
    stars = tr.agg(base=("flux", "median"), count=("flux", "size"), g=("mag", "median"))
    stars = stars[(stars["count"] >= 8) & stars.g.between(9, 13)].copy()
    stars["mad"] = (
        1.4826
        * (train.flux / train.source_id.map(stars.base) - 1)
        .abs()
        .groupby(train.source_id)
        .median()
        * 1e6
    )
    field = ~stars.index.isin(STARS.values())
    check = field & ((stars.index.to_numpy() // 128) % 3 == 0)
    ref = field & ~check
    cut = stars.loc[ref, "mad"].quantile(0.75)
    stars["reference"] = ref & (stars.mad <= cut)
    stars["check"] = check & (stars.mad <= cut)
    o = obs.loc[obs.group == group].join(stars, on="source_id", how="inner")
    o["loss"] = 1e6 * (1 - o.flux / o.base)
    refs = o[o.reference]
    held = o[o.check | (o.source_id == HOST)].copy()
    for key, columns in [("field", []), ("row_only", ["row"]), ("flag_only", ["flag"])]:
        keys = ["visit", *columns]
        controls = refs.groupby(keys).loss.agg(["median", "size"])
        controls["median"] = controls["median"].where(controls["size"] >= 5)
        held = held.join(
            controls.rename(columns={"median": key, "size": key + "_n"}), on=keys
        )
    return held


def scatter(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def validate(d):
    held = d[(d.check) & (~d.event)]
    out = []
    for key in ["field", "row_only", "flag_only"]:
        for part, f in [
            ("stars", held),
            ("target", d[(d.source_id == HOST) & ~d.event]),
        ]:
            g = f.dropna(subset=[key])
            z = g.loss - g[key]
            out.append(
                {
                    "sample": part,
                    "control": key,
                    "stars": g.source_id.nunique(),
                    "available": len(f),
                    "used": len(g),
                    "groups": g.group.nunique(),
                    "median_n": g[key + "_n"].median(),
                    "before_mad": scatter(g.loss),
                    "after_mad": scatter(z),
                    "before_rms": np.sqrt(np.mean(g.loss**2)),
                    "after_rms": np.sqrt(np.mean(z * z)),
                }
            )
    return pd.DataFrame(out)


def paired(d):
    host = d[d.source_id == HOST].sort_values("visit").copy()
    host["t"] = btjd(host.epoch, "TCB")
    hits = host[host.hit]
    gap = np.diff(hits.t)[0]
    z = shape(hits.t.to_numpy(), CLOCK["c"])
    pairs = []
    for group, a in host[~host.event].groupby("group"):
        choices = [
            (abs(b.t - c.t - gap) * 86400, c.visit, b.visit)
            for c, b in combinations(a.itertuples(), 2)
        ]
        if choices and min(choices)[0] < 300:
            pairs.append(min(choices)[1:])
    op = z / (z @ z)
    events = []
    results = []
    host["uncorrected"] = 0.0
    host["uncorrected_n"] = 0
    for key in ["uncorrected", "field", "row_only", "flag_only"]:
        h = host[host.hit]
        for r in h.itertuples():
            events.append(
                {
                    "control": key,
                    "visit": r.visit,
                    "btjd": r.t,
                    "raw_ppm": r.loss,
                    "reference_ppm": getattr(r, key),
                    "n": getattr(r, key + "_n"),
                    "corrected_ppm": r.loss - getattr(r, key),
                }
            )
        depth = h.loss.to_numpy() - h[key].to_numpy()
        all_delta = (host.loss - host[key]).set_axis(host.visit)
        vals = np.array([all_delta.loc[list(p)].to_numpy() @ op for p in pairs])
        vals = vals[np.isfinite(vals)]
        supported = np.isfinite(depth).all() and len(vals) >= 5
        raw = depth @ op
        fake = (
            1e6 * (1 - h.flux.to_numpy() / h.base.to_numpy() * (1 - 484e-6 * z))
            - h[key].to_numpy()
        )
        results.append(
            {
                "control": key,
                "available": supported,
                "depth_ppm": raw,
                "control_pairs": len(vals),
                "reference_ppm": h[key].to_numpy() @ op,
                "control_median": np.median(vals) if len(vals) else np.nan,
                "control_mad": scatter(vals) if len(vals) else np.nan,
                "control_rms": np.sqrt(np.mean(vals**2)) if len(vals) else np.nan,
                "rank_tail": (1 + sum(vals >= raw)) / (1 + len(vals))
                if supported
                else np.nan,
                "injection_ppm": op @ fake - raw,
            }
        )
    return pd.DataFrame(events), pd.DataFrame(results)


def run():
    obs, _target = observations()
    d = pd.concat([heldout(obs, g) for g in obs.group.unique()], ignore_index=True)
    validation = validate(d)
    print(validation.round(2).to_string(index=False), flush=True)
    events, estimate = paired(d)
    for name, table in [
        ("validation", validation),
        ("events", events),
        ("estimate", estimate),
    ]:
        table.to_csv(f"compare669_{name}.csv", index=False, float_format="%.12g")
        if name != "validation":
            print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
