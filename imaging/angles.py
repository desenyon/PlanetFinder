import numpy as np
import pandas as pd

from imaging.profiles import SID


def prepare(d, h=3):
    d = d.query(
        "13.05<phot_g_mean_mag<15.95 and 0.15<bp_rp<2.1 and center>=5 and center<=12 and total>10000"
    ).copy()
    d["v"] = np.log(d["p" + str(h)] / d.p1)
    d = d[np.isfinite(d.v)].copy()
    refs = (d.source_id != SID) & (d.ruwe < 1.25) & (d.ipd_frac_multi_peak == 0)
    # Match optical channel, approximate crossing time and CCD. Remove detector sensitivity.
    by = ["group", "ccd_row", "ccd"]
    med = d[refs].groupby(by).v.agg(["median", "size"])
    d = d.join(med, on=by)
    d = d[d["size"] >= 8].copy()
    d["res"] = d.v - d["median"]
    # Robustly fit periodic dependence on the subpixel location.
    ph = 2 * np.pi * d.al.values
    x = np.array([np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph)]).T
    fit = d.res - d.groupby("source_id").res.transform("median")
    good = (
        (abs(fit) < 0.12)
        & (d.source_id != SID)
        & (d.ipd_frac_multi_peak == 0)
        & (d.ruwe < 1.25)
    )
    d["val"] = d.res - x @ np.linalg.lstsq(x[good], fit[good], rcond=None)[0]
    b = d.groupby(["source_id", "transit_id"], as_index=False).agg(
        theta=("theta", "median"),
        r=("val", "median"),
        n=("val", "size"),
        step=("pixel", "median"),
        mag=("phot_g_mean_mag", "first"),
        color=("bp_rp", "first"),
        ruwe=("ruwe", "first"),
        mp=("ipd_frac_multi_peak", "first"),
    )
    return b[b.n >= 4]


def proj(theta):
    x = np.column_stack([np.cos(2 * theta), np.sin(2 * theta), np.ones(len(theta))])
    return np.linalg.pinv(x)[:2]


def summary(v):
    r = v.r.values
    # Exclude isolated extreme measurements using a generous robust limit.
    keep = abs(r - np.median(r)) < max(0.08, 8 * np.median(abs(r - np.median(r))))
    v = v[keep]
    r = r[keep]
    theta = np.radians(v.theta.values)
    p = proj(theta)
    beta = p @ r
    return [
        len(v),
        *beta,
        np.linalg.norm(beta),
        np.median(abs(r - np.median(r))),
        *v.iloc[0][["mag", "color", "ruwe", "mp"]].values,
    ]


def measure(d, h):
    b = prepare(d, h)
    groups = {int(k): v for k, v in b.groupby("source_id") if len(v) >= 45}
    s = pd.DataFrame.from_dict(
        {k: summary(v) for k, v in groups.items()},
        orient="index",
        columns=["n", "c", "s", "amp", "mad", "mag", "color", "ruwe", "mp"],
    )
    controls = s[
        (s.index != SID)
        & (s.n >= 45)
        & (s.ruwe < 1.25)
        & (s.mp == 0)
        & (s.mag < 15.2)
        & (s.color.between(0.35, 1.3))
    ]
    t = groups[SID]
    xy = controls[["c", "s"]].values
    bias = np.median(xy, axis=0)
    dist = np.linalg.norm(xy - bias, axis=1)
    threshold = dist.max()
    score = np.linalg.norm(s.loc[SID, ["c", "s"]].values - bias)
    print(
        h,
        "target",
        s.loc[SID].round(6).to_dict(),
        "controls",
        len(controls),
        "bias",
        bias,
        "score",
        score,
        "exceed",
        sum(dist >= score),
        "q",
        np.quantile(dist, [0.5, 0.9, 0.95, 0.99, 1]),
    )
    print("worst", controls.iloc[dist.argmax()].round(5).to_dict())
    s.to_csv("scan" + str(h) + ".csv")
    if h == 3:
        t.to_csv("target_visits.csv", index=False)
    theta = np.radians(t.theta.values)
    p = proj(theta)
    angles = np.arange(180)
    source = s.loc[SID, ["c", "s"]].values - bias
    out = []
    for mas in [10, 15, 20, 24, 25, 30, 35, 40, 48, 50, 60, 75, 90, 100, 120, 150]:
        offset = (
            mas * np.cos(theta[:, None] - np.radians(angles)) / t.step.values[:, None]
        )
        # Binary modulation of Fourier power for two translated copies of the same LSF.
        for dm in np.arange(0, 6.01, 0.1):
            ratio = 10 ** (-0.4 * dm)
            k = 4 * ratio / (1 + ratio) ** 2

            def ln(freq, k=k, offset=offset):
                return np.log(
                    np.maximum(1e-12, 1 - k * np.sin(np.pi * freq * offset / 18) ** 2)
                )

            mod = p @ (ln(h) - ln(1))
            tests = np.linalg.norm(source[:, None] - mod, axis=0)
            inj = np.linalg.norm(source[:, None] + mod, axis=0)
            out.append(
                (
                    mas,
                    dm,
                    np.mean(inj > threshold),
                    np.mean(tests > threshold),
                    tests.min(),
                    threshold,
                )
            )
    r = pd.DataFrame(
        out,
        columns=["mas", "dm", "recover", "inconsistent", "min_distance", "threshold"],
    )
    print(
        r.query("recover>=.95 and inconsistent>=.95")
        .groupby("mas")
        .dm.max()
        .round(1)
        .to_dict()
    )
    r.to_csv("gaia_grid" + str(h) + ".csv", index=False)


if __name__ == "__main__":
    d = pd.read_parquet("features.parquet")
    for h in [3, 2, 4]:
        measure(d, h)
